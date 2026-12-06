"""How much do the potential model and nearby molecular clouds move the perihelion?

Re-runs the Galactic-potential integration for the first N draws of simulate.py's
Monte Carlo with:
  - the disc mass scaled by 0.8 / 1.2 (local midplane density ~0.08 / ~0.12 Msun/pc^3,
    bracketing published values ~0.08-0.10)
  - the nearest giant molecular cloud complexes added as point masses that move with
    the Sun (masses are deliberately generous; distances roughly from Zucker et al. 2020)
"""
import json
from pathlib import Path

import numpy as np
import astropy.units as u
from astropy.coordinates import SkyCoord, Galactocentric

import simulate as S

HERE = Path(__file__).parent
N = 4000

# name, l, b (deg), distance (pc), mass (Msun, generous)
CLOUDS = [
    ("Ophiuchus", 353, 17, 140, 1e4),
    ("Lupus", 340, 15, 155, 1e4),
    ("Taurus", 172, -15, 140, 2e4),
    ("Chamaeleon", 300, -16, 190, 1e4),
    ("Corona Australis", 0, -19, 150, 5e3),
    ("Perseus", 160, -20, 295, 3e4),
    ("Aquila Rift/Serpens", 28, 3, 260, 1e5),
    ("Orion A+B", 209, -18, 420, 2e5),
]


def cloud_positions():
    c = SkyCoord(l=[r[1] for r in CLOUDS] * u.deg, b=[r[2] for r in CLOUDS] * u.deg,
                 distance=[r[3] for r in CLOUDS] * u.pc, frame="galactic").transform_to(Galactocentric())
    return np.stack([c.x.to_value(u.pc), c.y.to_value(u.pc), c.z.to_value(u.pc)], 1), np.array([r[4] for r in CLOUDS])


def run(x, v, xs, vs, disc_scale=1.0, cloud_scale=0.0, t_end=2.0, dt=0.002):
    base_M = S.MN["M"]
    S.MN["M"] = base_M * disc_scale
    cx0, cm = cloud_positions()
    cm = cm * cloud_scale
    pos = np.vstack([xs, x]); vel = np.vstack([vs, v])
    best_d = np.full(len(x), np.inf); best_t = np.zeros(len(x))

    def acc(p, tt):
        a = S.accel(p)
        if cloud_scale:
            cx = cx0 + vs * tt                       # clouds ride along with the Sun's orbit
            for k in range(len(cm)):
                r = p - cx[k]
                a -= S.G * cm[k] * r / (np.einsum("ij,ij->i", r, r)[:, None] ** 1.5 + 1e-12)
        return a

    try:
        a = acc(pos, 0.0)
        for k in range(int(round(t_end / dt)) + 1):
            dx, dv = pos[1:] - pos[0], vel[1:] - vel[0]
            tau = np.clip(-np.einsum("ij,ij->i", dx, dv) / np.einsum("ij,ij->i", dv, dv), -dt, dt)
            d = np.linalg.norm(dx + dv * tau[:, None], axis=1)
            m = d < best_d
            best_d[m], best_t[m] = d[m], k * dt + tau[m]
            vel += 0.5 * dt * a; pos += dt * vel; a = acc(pos, (k + 1) * dt); vel += 0.5 * dt * a
    finally:
        S.MN["M"] = base_M
    return best_d * S.PC_LY, best_t


def main():
    S.below_normal_priority()
    rng = np.random.default_rng(S.SEED)
    row, mean, cov, rv, rv_err = S.load_star()
    s = S.draw(mean, cov, rv, rv_err, N, rng)
    x, v, xs, vs = S.galactocentric(s)
    lin = np.linalg.norm(S.linear_perihelion(x - xs, v - vs)[1], axis=1) * S.PC_LY
    base, _ = run(x, v, xs, vs)
    out = {"n": N, "straight_line_ly": float(np.median(lin)), "potential_ly": float(np.median(base))}
    for name, kw in [("disc_x0.8", dict(disc_scale=0.8)), ("disc_x1.2", dict(disc_scale=1.2)),
                     ("plus_clouds", dict(cloud_scale=1.0)), ("plus_clouds_x3", dict(cloud_scale=3.0))]:
        d, _ = run(x, v, xs, vs, **kw)
        out[name] = {"median_ly": float(np.median(d)), "median_shift_vs_potential_ly": float(np.median(d - base))}
    (HERE / "sensitivity.json").write_text(json.dumps(out, indent=2))
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
