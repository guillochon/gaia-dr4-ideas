"""Stage 1+2 for the 300 pc survey (or another folder holding a prefilter_<N>pc.ecsv, given as argument): Galactic-potential perihelia, quality cuts, ranking.

Input: prefilter_300pc.ecsv (fetch300.py; already cut on ruwe, parallax_over_error,
rv_expected_sig_to_noise and straight-line perihelion < 10 pc within 20 Myr).
Drops unreliable_astrometry and white dwarfs, integrates every remaining star with the
Sun in the same potential as ../gaia-dr4-3619192060701871872/simulate.py, keeps perihelia
< 3 pc, names them via SIMBAD, and writes ranked.ecsv (same columns as ../encounters-100pc).
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.table import Table

HERE = Path(__file__).parent
DIR = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else HERE
sys.path.insert(0, str(HERE.parent / "gaia-dr4-3619192060701871872"))
sys.path.insert(0, str(HERE.parent / "encounters-100pc"))
import simulate as S  # noqa: E402
import parallel as P  # noqa: E402
from rank import simbad_names  # noqa: E402

T_MAX = 20.0
KEEP_PC = 3.0


def main():
    S.below_normal_priority()
    t = Table.read(next(DIR.glob("prefilter_*pc.ecsv")))
    A = lambda k: np.asarray(t[k], dtype=float)
    unrel = np.asarray(t["unreliable_astrometry"]).astype(str) == "True"
    M_G = A("phot_g_mean_mag") + 5 * np.log10(A("parallax") / 100)
    wd = (A("bp_rp") < 1.0) & (M_G > 10)
    ok = ~unrel & ~wd
    print(f"{len(t)} prefiltered -> {ok.sum()} after unreliable_astrometry / white-dwarf cuts")
    t = t[ok]
    A = lambda k: np.asarray(t[k], dtype=float)
    s = dict(ra=A("ra"), dec=A("dec"), plx=A("parallax"), pmra=A("pmra"), pmdec=A("pmdec"), rv=A("radial_velocity"))
    x, v, xs, vs = S.galactocentric(s)
    t_lin, p_lin, _ = S.linear_perihelion(x - xs, v - vs)
    df = pd.DataFrame({"source_id": np.asarray(t["source_id"]), "ra": s["ra"], "dec": s["dec"],
                       "parallax": s["plx"], "rv": s["rv"], "radial_velocity_error": A("radial_velocity_error"),
                       "rv_expected_sig_to_noise": A("rv_expected_sig_to_noise"), "ruwe": A("ruwe"),
                       "G": A("phot_g_mean_mag"), "bp_rp": A("bp_rp"), "M_G": A("phot_g_mean_mag") + 5 * np.log10(s["plx"] / 100),
                       "dist_pc": 1000 / s["plx"], "v_rel_kms": np.linalg.norm(v - vs, axis=1) / S.KMS,
                       "t_lin_Myr": t_lin, "d_lin_pc": np.linalg.norm(p_lin, axis=1),
                       "t_gal_Myr": np.nan, "d_gal_pc": np.nan})
    for backward in (False, True):
        idx = np.flatnonzero(((df.t_lin_Myr < 0) == backward).to_numpy())
        if not len(idx):
            continue
        t_end = min(T_MAX, float(df.t_lin_Myr.abs().iloc[idx].max()) * 1.3 + 0.2)
        tg, pg, _ = P.galaxy_perihelion_par(x[idx], v[idx], xs, vs, t_end=t_end, dt=0.004, backward=backward)
        df.loc[df.index[idx], "t_gal_Myr"] = tg
        df.loc[df.index[idx], "d_gal_pc"] = np.linalg.norm(pg, axis=1)
        print(f"{'past' if backward else 'future'}: integrated {len(idx)} stars to {t_end:.1f} Myr")
    # a perihelion at the end of the integration window is a lower bound, not a perihelion
    edge = (df.t_gal_Myr.abs() > T_MAX - 0.05)
    good = df[(df.d_gal_pc < KEEP_PC) & ~edge].sort_values("d_gal_pc").copy()
    good["d_gal_ly"] = good.d_gal_pc * S.PC_LY
    names = simbad_names([int(i) for i in good.source_id])
    good["simbad"] = good.source_id.map(lambda i: names.get(int(i), ""))
    Table.from_pandas(good).write(DIR / "ranked.ecsv", format="ascii.ecsv", overwrite=True)
    cols = ["source_id", "simbad", "dist_pc", "G", "bp_rp", "rv", "radial_velocity_error", "ruwe",
            "t_gal_Myr", "d_gal_pc", "d_gal_ly", "d_lin_pc"]
    with pd.option_context("display.width", 250, "display.max_columns", 20):
        print(f"\n{len(good)} stars with perihelion < {KEEP_PC} pc\nFUTURE")
        print(good[good.t_gal_Myr > 0][cols].head(25).round(3).to_string(index=False))
        print("\nPAST")
        print(good[good.t_gal_Myr < 0][cols].head(12).round(3).to_string(index=False))


if __name__ == "__main__":
    main()
