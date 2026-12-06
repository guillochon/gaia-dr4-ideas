"""Stage 1: closest solar approach of every DR4 star within 100 pc that has an RV.

Central values only. Straight-line perihelion for all of them; every star whose
straight-line perihelion is within CAND_PC and within T_MAX Myr (past or future)
is then integrated with the Sun in the same Milky Way potential as the
single-star study (../gaia-dr4-3619192060701871872/simulate.py).

Writes perihelia_linear.parquet (all stars) and candidates.ecsv (integrated ones).
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.table import Table

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE.parent / "gaia-dr4-3619192060701871872"))
import simulate as S  # noqa: E402
import parallel as P  # noqa: E402

CAND_PC = 3.0      # straight-line perihelion cut for the potential integration
T_MAX = 15.0       # Myr; beyond this neither model is meant to be trusted


def main():
    S.below_normal_priority()
    t = Table.read(HERE / "dr4_rv_within_100pc.ecsv")
    A = lambda k: np.asarray(t[k], dtype=float)
    s = dict(ra=A("ra"), dec=A("dec"), plx=A("parallax"), pmra=A("pmra"), pmdec=A("pmdec"), rv=A("radial_velocity"))
    x, v, xs, vs = S.galactocentric(s)
    t_lin, p_lin, _ = S.linear_perihelion(x - xs, v - vs)
    d_lin = np.linalg.norm(p_lin, axis=1)
    df = pd.DataFrame({"source_id": np.asarray(t["source_id"]), "parallax": s["plx"], "rv": s["rv"],
                       "G": A("phot_g_mean_mag"), "bp_rp": A("bp_rp"),
                       "dist_pc": 1000 / s["plx"], "v_rel_kms": np.linalg.norm(v - vs, axis=1) / S.KMS,
                       "t_lin_Myr": t_lin, "d_lin_pc": d_lin})
    df.to_parquet(HERE / "perihelia_linear.parquet")
    print(f"{len(df)} stars; straight-line perihelion < {CAND_PC} pc within {T_MAX} Myr:",
          int(((df.d_lin_pc < CAND_PC) & (df.t_lin_Myr.abs() < T_MAX)).sum()))

    df["t_gal_Myr"] = np.nan
    df["d_gal_pc"] = np.nan
    for backward in (False, True):
        m = (df.d_lin_pc < CAND_PC) & (df.t_lin_Myr.abs() < T_MAX) & ((df.t_lin_Myr < 0) == backward)
        idx = np.flatnonzero(m.to_numpy())
        if not len(idx):
            continue
        t_end = min(T_MAX, df.t_lin_Myr.abs().iloc[idx].max() * 1.3 + 0.2)
        tg, pg, _ = P.galaxy_perihelion_par(x[idx], v[idx], xs, vs, t_end=t_end, backward=backward)
        df.loc[df.index[idx], "t_gal_Myr"] = tg
        df.loc[df.index[idx], "d_gal_pc"] = np.linalg.norm(pg, axis=1)
        print(f"{'past' if backward else 'future'}: integrated {len(idx)} stars to {t_end:.2f} Myr")

    cand = df[df.d_gal_pc.notna()].sort_values("d_gal_pc")
    cand["d_gal_ly"] = cand.d_gal_pc * S.PC_LY
    Table.from_pandas(cand).write(HERE / "candidates.ecsv", format="ascii.ecsv", overwrite=True)
    with pd.option_context("display.width", 200, "display.max_columns", 20):
        print("\nfuture, closest 20:")
        print(cand[cand.t_gal_Myr > 0].head(20).round(4).to_string(index=False))
        print("\npast, closest 10:")
        print(cand[cand.t_gal_Myr < 0].head(10).round(4).to_string(index=False))


if __name__ == "__main__":
    main()
