"""Stage 3: Monte Carlo of the TOP closest future encounters in ranked.ecsv.

Same method as ../gaia-dr4-3619192060701871872/simulate.py: full DR4 6x6 astrometric
covariance plus Gaussian RV; straight-line perihelion for N_LIN draws and Galactic-potential
perihelion for N_GAL draws. Stars SIMBAD didn't name by DR4 id are looked up again through
their DR3 counterpart (gaiadr4.dr3_neighbourhood). Writes mc_top.json and mc_top.npz.
"""
import json
import sys
from pathlib import Path

import numpy as np
from astropy.table import Table

HERE = Path(__file__).parent
# optional argument: another survey folder holding ranked.ecsv and full DR4 rows
# --past: the closest PAST passes instead (integrated backward), written to mc_past.json / .npz
# --top N: keep the N closest (default 10); N != 10 writes mc_top<N>.* / mc_past<N>.* so the top-10 files stay
PAST = "--past" in sys.argv
_argv = sys.argv[1:]
TOP = int(_argv[_argv.index("--top") + 1]) if "--top" in _argv else 10
ARGS = [a for i, a in enumerate(_argv) if a not in ("--past", "--top") and not (i and _argv[i - 1] == "--top")]
DIR = Path(ARGS[0]).resolve() if ARGS else HERE
OUT = ("mc_past" if PAST else "mc_top") + ("" if TOP == 10 else str(TOP))
sys.path.insert(0, str(HERE.parent / "gaia-dr4-3619192060701871872"))
import simulate as S  # noqa: E402
from fetch import query  # noqa: E402
from rank import simbad_names  # noqa: E402
import parallel as P  # noqa: E402

N_LIN, N_GAL = 50_000, 5_000


def q(a):
    return dict(zip(["p2.5", "p16", "p50", "p84", "p97.5"], np.percentile(a, [2.5, 16, 50, 84, 97.5]).round(4).tolist()))


def main():
    S.below_normal_priority()
    ranked = Table.read(DIR / "ranked.ecsv")
    fut = ranked[(ranked["t_gal_Myr"] < 0) if PAST else (ranked["t_gal_Myr"] > 0)][:TOP]
    full = Table.read(next([DIR / "candidates_full.ecsv"] if (DIR / "candidates_full.ecsv").exists() else DIR.glob("prefilter_*pc.ecsv")))
    full.add_index("source_id")

    # names for stars whose DR4 id isn't a DR3 id
    unnamed = [int(r["source_id"]) for r in fut if not str(r["simbad"]).strip() or str(r["simbad"]) == "--"]
    alias = {}
    if unnamed:
        nb = query("SELECT source_id, dr3_source_id FROM gaiadr4.dr3_neighbourhood WHERE probable_match = 'True' "
                   f"AND source_id IN ({','.join(map(str, unnamed))})", queue="5m")
        dr3 = {int(r["source_id"]): int(r["dr3_source_id"]) for r in nb}
        names = simbad_names(sorted(set(dr3.values())))
        alias = {k: names.get(v, "") for k, v in dr3.items()}

    rng = np.random.default_rng(S.SEED)
    out, arrays = [], {}
    for r in fut:
        sid = int(r["source_id"])
        name = str(r["simbad"]).strip()
        name = alias.get(sid, "") if name in ("", "--") else name
        row = full.loc[sid]
        _, mean, cov, rv, rv_err = S.load_star(row)
        s = S.draw(mean, cov, rv, rv_err, N_LIN, rng)
        x, v, xs, vs = S.galactocentric(s)
        tl, pl, _ = S.linear_perihelion(x - xs, v - vs)
        t_end = abs(float(r["t_gal_Myr"])) * 1.4 + 0.05
        dt = min(0.002, t_end / 2000)
        tg, pg, _ = P.galaxy_perihelion_par(x[:N_GAL], v[:N_GAL], xs, vs, t_end=t_end, dt=dt, backward=PAST)
        dl, dg = np.linalg.norm(pl, axis=1) * S.PC_LY, np.linalg.norm(pg, axis=1) * S.PC_LY
        arrays[f"{sid}_d_lin"], arrays[f"{sid}_d_gal"] = dl, dg
        arrays[f"{sid}_t_lin"], arrays[f"{sid}_t_gal"] = tl, tg
        rec = {"source_id": sid, "name": name or None, "dist_pc": round(float(r["dist_pc"]), 3),
               "G": round(float(r["G"]), 3), "bp_rp": round(float(r["bp_rp"]), 3),
               "rv_kms": round(rv, 3), "rv_err": round(rv_err, 3), "ruwe": round(float(r["ruwe"]), 3),
               "d_gal_ly": q(dg), "t_gal_Myr": q(tg), "d_lin_ly": q(dl), "t_lin_Myr": q(tl),
               "P_within_1ly": float(np.mean(dg < 1)), "P_within_proxima_today": float(np.mean(dg < S.PROXIMA_PC * S.PC_LY))}
        out.append(rec)
        print(f"{sid:>20} {name or '(no name)':<24} d = {rec['d_gal_ly']['p50']:.3f} "
              f"[{rec['d_gal_ly']['p16']:.3f}, {rec['d_gal_ly']['p84']:.3f}] ly   "
              f"t = {rec['t_gal_Myr']['p50']:.4f} Myr   (straight line {rec['d_lin_ly']['p50']:.3f} ly)")
    (DIR / f"{OUT}.json").write_text(json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")
    np.savez_compressed(DIR / f"{OUT}.npz", **arrays)


if __name__ == "__main__":
    main()
