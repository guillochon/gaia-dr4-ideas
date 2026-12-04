"""Monte Carlo (straight line, Galactic potential, all known effects) for the closest supplement stars.

Same three models as ../encounters-100pc/mc_top.py and mc_effects.py, for every star in
lit_ranked.ecsv whose nominal closest approach is < CAND_PC. The TOP future and TOP past passes
by 'all known effects' median are kept: some nominally close passes come from a proper motion
smaller than its error, and the Monte Carlo moves them far away. Each star's input row:
  - DR4 astrometry (full covariance) from lit_dr4_rows.ecsv when lit_survey.py used it, with the
    radial velocity replaced by the literature value;
  - otherwise SIMBAD's astrometry with its quoted errors and no correlations (parallax error
    10% and proper-motion error 1 mas/yr if none is quoted).
Writes mc_top.json / mc_top.npz (future) and mc_past.json / mc_past.npz (past), in the format
../encounters-100pc/plot_top.py reads. Runs on all cores (../gaia-dr4-3619192060701871872/parallel.py).
"""
import json
import sys
import time
from pathlib import Path

import numpy as np
from astropy.table import Table

HERE = Path(__file__).parent
DIR = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else HERE   # working folder (default this one)
sys.path.insert(0, str(HERE.parent / "gaia-dr4-3619192060701871872"))
sys.path.insert(0, str(HERE.parent / "encounters-100pc"))
import simulate as S  # noqa: E402
import parallel as P  # noqa: E402

TOP = 10
CAND_PC = 1.5
N_LIN, N_GAL, N_FULL = 50_000, 5_000, 5_000
# DR4 solutions with RUWE above this are likely binaries: their quoted errors are too small. For them
# "all known effects" is run a second time with the astrometric errors multiplied by the RUWE
# (d_full_ruwe_ly), a rough upper scale for the underestimate.
RUWE_FLAG = 1.4
NAMES = ["ra", "dec", "parallax", "pmra", "pmdec", "pseudocolour"]


def q(a):
    return dict(zip(["p2.5", "p16", "p50", "p84", "p97.5"], np.percentile(a, [2.5, 16, 50, 84, 97.5]).round(4).tolist()))


def clean(name):
    name = " ".join(str(name).split())
    for pre in ("NAME ", "* ", "V* "):
        if name.startswith(pre):
            name = name[len(pre):]
    return {"Scholz's star": "Scholz's Star", "tet Col": "θ Col", "alf Cen A": "α Cen A", "alf Cen B": "α Cen B"}.get(name, name)


def star_row(r, d4):
    """A one-row gaia_source-like table for effects.perihelia / simulate.load_star."""
    sid = int(r["gaia"])
    if str(r["astrometry"]) == "Gaia DR4":
        t = d4[d4["source_id"] == sid][:1].copy()
    else:
        t = Table()
        plx, eplx = float(r["plx_value"]), float(r["plx_err"]) if np.isfinite(float(r["plx_err"])) else 0.1 * float(r["plx_value"])
        epm = float(r["pm_err_maj"]) if np.isfinite(float(r["pm_err_maj"])) else 1.0
        vals = dict(ra=float(r["ra"]), dec=float(r["dec"]), parallax=plx, pmra=float(r["pmra"]), pmdec=float(r["pmdec"]),
                    pseudocolour=0.0, ra_error=1.0, dec_error=1.0, parallax_error=eplx, pmra_error=epm,
                    pmdec_error=epm, pseudocolour_error=0.0)
        for i in range(6):
            for j in range(i + 1, 6):
                vals[f"{NAMES[i]}_{NAMES[j]}_corr"] = 0.0
        giant = any(k in str(r["sp_type"]) for k in ("III", "II", "Ib", "Ia"))
        vals["phot_g_mean_mag"] = (0.0 if giant else 5.0) - 5 * np.log10(plx / 100)   # only the dwarf/giant split is used
        vals["source_id"] = sid
        for k, v in vals.items():
            t[k] = [v]
    for k in NAMES:                                    # 5-parameter DR4 solutions have no pseudocolour
        if np.ma.is_masked(t[k][0]) or not np.isfinite(float(t[k][0])):
            t[k] = [0.0]
        if np.ma.is_masked(t[k + "_error"][0]) or not np.isfinite(float(t[k + "_error"][0])):
            t[k + "_error"] = [0.0]
    for i in range(6):
        for j in range(i + 1, 6):
            c = f"{NAMES[i]}_{NAMES[j]}_corr"
            if np.ma.is_masked(t[c][0]) or not np.isfinite(float(t[c][0])):
                t[c] = [0.0]
    t["radial_velocity"] = [float(r["rvz_radvel"])]
    t["radial_velocity_error"] = [float(r["rvz_err"])]
    return t


def run(sel, d4, past, tag):
    out, arrays = [], {}
    for k, r in enumerate(sel):
        sid = int(r["gaia"]) if int(r["gaia"]) > 0 else -(k + 1)
        tab = star_row(r, d4)
        row = tab[0]
        _, mean, cov, rv, rv_err = S.load_star(row)
        rng = np.random.default_rng([S.SEED, abs(sid) % 2 ** 32, 1])
        s = S.draw(mean, cov, rv, rv_err, N_LIN, rng)
        x, v, xs, vs = S.galactocentric(s)
        tl, pl, _ = S.linear_perihelion(x - xs, v - vs)
        t_end = abs(float(r["t_gal_Myr"])) * 1.4 + 0.05
        dt = min(0.002, t_end / 2000)
        tg, pg, _ = P.galaxy_perihelion_par(x[:N_GAL], v[:N_GAL], xs, vs, t_end=t_end, dt=dt, backward=past)
        t_full_end = max(abs(np.percentile(tg, 2.5)), abs(np.percentile(tg, 97.5))) * 1.35 + 0.05
        df, tf = P.perihelia_par(row, N_FULL, (S.SEED + 7, abs(sid) % 2 ** 32, 0), t_full_end, backward=past)
        dl, dg, df = (np.linalg.norm(pl, axis=1) * S.PC_LY, np.linalg.norm(pg, axis=1) * S.PC_LY, df * S.PC_LY)
        ruwe = None if np.ma.is_masked(r["ruwe"]) or not np.isfinite(float(r["ruwe"])) else float(r["ruwe"])
        dr = None
        if str(r["astrometry"]) == "Gaia DR4" and ruwe and ruwe > RUWE_FLAG:
            dr, tr = P.perihelia_par(row, N_FULL, (S.SEED + 7, abs(sid) % 2 ** 32, 1), t_full_end * 1.5, backward=past,
                                     astro_inflate=ruwe)
            dr = dr * S.PC_LY
            arrays[f"{sid}_d_ruwe"], arrays[f"{sid}_t_ruwe"] = dr, tr
        for key, a in (("d_lin", dl), ("d_gal", dg), ("d_full", df), ("t_lin", tl), ("t_gal", tg), ("t_full", tf)):
            arrays[f"{sid}_{key}"] = a
        rec = {"source_id": sid, "name": clean(r["main_id"]), "dist_pc": round(float(r["dist_pc"]), 3),
               "astrometry": str(r["astrometry"]), "ruwe": None if np.ma.is_masked(r["ruwe"]) or not np.isfinite(float(r["ruwe"])) else round(float(r["ruwe"]), 2),
               "rv_kms": round(rv, 3), "rv_err": round(rv_err, 3), "rv_source": str(r["rv_source"]),
               "d_lin_ly": q(dl), "t_lin_Myr": q(tl), "d_gal_ly": q(dg), "t_gal_Myr": q(tg),
               "d_full_ly": q(df), "t_full_Myr": q(tf)}
        if dr is not None:
            rec["d_full_ruwe_ly"] = q(dr)
        out.append(rec)
        print(f"  {rec['name']:<28} straight {rec['d_lin_ly']['p50']:6.2f}  potential {rec['d_gal_ly']['p50']:6.2f}  "
              f"all effects {rec['d_full_ly']['p50']:5.2f} [{rec['d_full_ly']['p16']:.2f}, {rec['d_full_ly']['p84']:.2f}] ly"
              f"  at {rec['t_full_Myr']['p50']:+.3f} Myr", flush=True)
    out.sort(key=lambda r: r["d_full_ly"]["p50"])
    (DIR / f"{tag}_all.json").write_text(json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")
    keep = out[:TOP]
    (DIR / f"{tag}.json").write_text(json.dumps(keep, indent=2, ensure_ascii=False), encoding="utf-8")
    ids = {str(r["source_id"]) for r in keep}
    np.savez_compressed(DIR / f"{tag}.npz", **{k: a for k, a in arrays.items() if k.rsplit("_", 2)[0] in ids})
    np.savez_compressed(DIR / f"{tag}_all.npz", **arrays)     # every candidate, for ../encounters-combined
    print(f"  kept the {len(keep)} closest of {len(out)} by all-effects median")


def main():
    S.below_normal_priority()
    t0 = time.time()
    ranked = Table.read(DIR / "lit_ranked.ecsv")
    d4 = Table.read(DIR / "lit_dr4_rows.ecsv")
    ranked = ranked[np.asarray(ranked["d_gal_pc"], float) < CAND_PC]
    tg = np.asarray(ranked["t_gal_Myr"], float)
    print("future")
    run(ranked[tg > 0], d4, False, "mc_top")
    print("past")
    run(ranked[tg < 0], d4, True, "mc_past")
    print(f"done in {time.time() - t0:.0f} s on {P.WORKERS} processes")


if __name__ == "__main__":
    main()
