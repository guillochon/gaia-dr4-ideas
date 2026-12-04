"""Past passes of the bright stars in the sky-color-history encounter list, redone with DR4.

That list (Hipparcos/XHIP astrometry and RVs, a simple flat-rotation-curve Galaxy) picked
stars that outshone Sirius at closest approach. Of its eleven, three have a DR4 radial
velocity (zeta Lep, nu Pup, zeta CMa) and theta Col has DR4 astrometry but no DR4 RV, so it is
run with the XHIP RV (45.3 +- 1.8 km/s). The others are too bright for usable DR4 data.
Each star: 5,000 draws over the DR4 covariance, straight line and Galactic potential
(backward). Writes sky_overlap.json.
"""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE.parent / "gaia-dr4-3619192060701871872"))
import simulate as S  # noqa: E402
from fetch import query  # noqa: E402
import parallel as P  # noqa: E402

STARS = {2996171698248699904: ("zeta Lep", None), 5557271829408912896: ("nu Pup", None),
         2896572746685604480: ("zeta CMa (Furud)", None), 2884917717270728064: ("theta Col", (45.30, 1.78))}
# sky-color-history/model/encounters.json (16/50/84th percentiles of closest approach, pc; time, Myr ago)
SKY = {"zeta Lep": ([1.25, 1.31, 1.37], [0.82, 0.85, 0.89]), "nu Pup": ([7.71, 8.66, 9.6], [3.36, 3.56, 3.79]),
       "zeta CMa (Furud)": ([11.66, 14.0, 17.99], [2.69, 3.27, 4.26]), "theta Col": ([1.54, 2.21, 2.92], [4.49, 4.73, 5.0])}
N = 5000


def q(a):
    return [round(float(x), 3) for x in np.percentile(a, [16, 50, 84])]


def main():
    S.below_normal_priority()
    t = query(f"SELECT * FROM gaiadr4.gaia_source WHERE source_id IN ({','.join(map(str, STARS))})", queue="5m")
    rng = np.random.default_rng(S.SEED + 21)
    out = []
    for row in t:
        sid = int(row["source_id"])
        name, rv_sub = STARS[sid]
        r = {k: row[k] for k in row.colnames}
        if rv_sub:
            r["radial_velocity"], r["radial_velocity_error"] = rv_sub
        _, mean, cov, rv, rv_err = S.load_star(r)
        s = S.draw(mean, cov, rv, rv_err, N, rng)
        x, v, xs, vs = S.galactocentric(s)
        tl, pl, _ = S.linear_perihelion(x - xs, v - vs)
        t_end = abs(float(np.median(tl))) * 1.8 + 0.5
        tg, pg, _ = P.galaxy_perihelion_par(x, v, xs, vs, t_end=t_end, dt=0.002, backward=True)
        rec = {"source_id": sid, "name": name, "rv_source": "XHIP" if rv_sub else "Gaia DR4",
               "dist_pc": round(1000 / float(row["parallax"]), 2),
               "d_lin_pc": q(np.linalg.norm(pl, axis=1)), "t_lin_Myr": q(tl),
               "d_gal_pc": q(np.linalg.norm(pg, axis=1)), "t_gal_Myr": q(tg),
               "sky_color_history": {"d_pc": SKY[name][0], "t_Myr_ago": SKY[name][1]}}
        out.append(rec)
        print(f"{name:18s} now {rec['dist_pc']:6.1f} pc  straight {rec['d_lin_pc'][1]:.2f} pc  "
              f"potential {rec['d_gal_pc']} pc at {rec['t_gal_Myr'][1]:.2f} Myr   "
              f"(sky-color-history {SKY[name][0][1]} pc, {SKY[name][1][1]} Myr ago)")
    (HERE / "sky_overlap.json").write_text(json.dumps(out, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
