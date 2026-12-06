"""Monte Carlo of the solar encounter of Gaia DR4 3619192060701871872.

Draws N samples of (ra, dec, parallax, pmra, pmdec, pseudocolour) from the
full DR4 6x6 astrometric covariance and the radial velocity from its own
Gaussian error, then finds each sample's perihelion (closest approach to the
Sun) two ways:

  linear  straight-line motion relative to the Sun (closed form)
  galaxy  star and Sun both integrated in an axisymmetric Milky Way potential
          (Miyamoto-Nagai disc + Plummer bulge + NFW halo); the Galactic tide
          over ~1.4 Myr bends the relative path by a measurable amount

A third, linear, run subtracts DR4's tentative_parallax_bias from the parallax
to show the size of the parallax zero-point systematic.

Writes samples.npz, results.json and the figures.
"""
import ctypes, json, sys
from pathlib import Path

import numpy as np
import astropy.units as u
from astropy.coordinates import SkyCoord, Galactocentric
from astropy.table import Table

HERE = Path(__file__).parent
N_LINEAR = 200_000
N_GALAXY = 20_000
N_FULL = 5_000                     # 'all known effects' draws (../encounters-100pc/effects.py)
SEED = 20261203

# units: pc, Myr, Msun
KMS = 1.0227121650537077          # pc/Myr per km/s
G = 4.498502151469554e-3          # pc^3 Msun^-1 Myr^-2
PC_LY = 3.261563777
K = 4.740470463533348             # km/s per (mas/yr * kpc)

# Proxima Centauri today, for scale
PROXIMA_PC = 1.3020


def below_normal_priority():
    if sys.platform == "win32":
        ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(), 0x4000)


def load_star(t=None, folder=HERE):
    """Mean vector, covariance and RV of a gaia_source row (default: this folder's star)."""
    if t is None:
        t = Table.read(folder / "gaia_dr4_source.ecsv")[0]
    names = ["ra", "dec", "parallax", "pmra", "pmdec", "pseudocolour"]
    mean = np.array([float(t[n]) for n in names])
    err = np.array([float(t[n + "_error"]) for n in names])
    err[:2] /= 3.6e6                                    # ra*, dec errors: mas -> deg
    err[0] /= np.cos(np.radians(mean[1]))               # ra_error is on ra*cos(dec)
    corr = np.eye(6)
    for i in range(6):
        for j in range(i + 1, 6):
            corr[i, j] = corr[j, i] = float(t[f"{names[i]}_{names[j]}_corr"])
    cov = corr * np.outer(err, err)
    rv, rv_err = float(t["radial_velocity"]), float(t["radial_velocity_error"])
    return t, mean, cov, rv, rv_err


def draw(mean, cov, rv, rv_err, n, rng, parallax_shift=0.0):
    a = rng.multivariate_normal(mean, cov, size=n)
    return dict(ra=a[:, 0], dec=a[:, 1], plx=a[:, 2] - parallax_shift,
                pmra=a[:, 3], pmdec=a[:, 4], rv=rng.normal(rv, rv_err, n))


def galactocentric(s):
    """Galactocentric position (pc) and velocity (pc/Myr) of samples and of the Sun."""
    c = SkyCoord(ra=s["ra"] * u.deg, dec=s["dec"] * u.deg, distance=(1000 / s["plx"]) * u.pc,
                 pm_ra_cosdec=s["pmra"] * u.mas / u.yr, pm_dec=s["pmdec"] * u.mas / u.yr,
                 radial_velocity=s["rv"] * u.km / u.s, frame="icrs")
    frame = Galactocentric()                           # astropy v4.0 defaults
    g = c.transform_to(frame)
    x = np.stack([g.x.to_value(u.pc), g.y.to_value(u.pc), g.z.to_value(u.pc)], 1)
    v = np.stack([g.v_x.to_value(u.km / u.s), g.v_y.to_value(u.km / u.s), g.v_z.to_value(u.km / u.s)], 1) * KMS
    # a point 1e-9 pc from the solar system barycentre, at rest relative to it
    # (an exact zero vector gives NaNs in astropy's spherical round trip)
    sun = SkyCoord(ra=0 * u.deg, dec=0 * u.deg, distance=1e-9 * u.pc, pm_ra_cosdec=0 * u.mas / u.yr,
                   pm_dec=0 * u.mas / u.yr, radial_velocity=0 * u.km / u.s, frame="icrs").transform_to(frame)
    xs = np.array([sun.x.to_value(u.pc), sun.y.to_value(u.pc), sun.z.to_value(u.pc)])
    vs = np.array([sun.v_x.to_value(u.km / u.s), sun.v_y.to_value(u.km / u.s), sun.v_z.to_value(u.km / u.s)]) * KMS
    return x, v, xs, vs


def linear_perihelion(dx, dv):
    t = -np.einsum("ij,ij->i", dx, dv) / np.einsum("ij,ij->i", dv, dv)
    return t, dx + dv * t[:, None], dv


# --- Milky Way potential (pc, Myr, Msun) -------------------------------------
MN = dict(M=6.8e10, a=3000.0, b=280.0)        # disc (MWPotential2014-like scale)
PL = dict(M=5.0e9, b=500.0)                   # bulge
NFW = dict(M=8.0e11, rs=16000.0)              # halo, M is the 'scale mass' 4*pi*rho0*rs^3


def accel(x):
    X, Y, Z = x[..., 0], x[..., 1], x[..., 2]
    R2 = X * X + Y * Y
    r2 = R2 + Z * Z
    r = np.sqrt(r2)
    # Miyamoto-Nagai
    zb = np.sqrt(Z * Z + MN["b"] ** 2)
    D = (R2 + (MN["a"] + zb) ** 2) ** 1.5
    f = -G * MN["M"] / D
    ax, ay, az = f * X, f * Y, f * Z * (MN["a"] + zb) / zb
    # Plummer
    f = -G * PL["M"] / (r2 + PL["b"] ** 2) ** 1.5
    ax, ay, az = ax + f * X, ay + f * Y, az + f * Z
    # NFW: M(<r) = M [ln(1+s) - s/(1+s)], s = r/rs
    s = r / NFW["rs"]
    f = -G * NFW["M"] * (np.log1p(s) - s / (1 + s)) / r ** 3
    ax, ay, az = ax + f * X, ay + f * Y, az + f * Z
    return np.stack([ax, ay, az], -1)


def galaxy_perihelion(x, v, xs, vs, t_end=3.5, dt=0.002, track_n=0, track_every=10, backward=False):
    """Leapfrog the Sun and all samples together; return perihelion time, vector, rel. velocity.

    track_n > 0 also returns (times, distances) of the first track_n samples, every
    track_every steps. backward=True integrates into the past (times come back negative).
    """
    sgn = -1.0 if backward else 1.0
    pos = np.vstack([xs, x])
    vel = sgn * np.vstack([vs, v])
    track_t, track_d = [], []
    n_steps = int(round(t_end / dt))
    best_d = np.full(len(x), np.inf)
    best_t = np.zeros(len(x))
    best_dx = np.zeros_like(x)
    best_dv = np.zeros_like(x)
    a = accel(pos)
    for k in range(n_steps + 1):
        dx, dv = pos[1:] - pos[0], vel[1:] - vel[0]
        # refine within this step by local linear closest approach, clipped to +-dt
        tau = np.clip(-np.einsum("ij,ij->i", dx, dv) / np.einsum("ij,ij->i", dv, dv), -dt, dt)
        p = dx + dv * tau[:, None]
        d = np.linalg.norm(p, axis=1)
        better = d < best_d
        best_d[better], best_t[better] = d[better], k * dt + tau[better]
        best_dx[better], best_dv[better] = p[better], dv[better]
        if track_n and k % track_every == 0:
            track_t.append(sgn * k * dt)
            track_d.append(np.linalg.norm(dx[:track_n], axis=1))
        # kick-drift-kick
        vel += 0.5 * dt * a
        pos += dt * vel
        a = accel(pos)
        vel += 0.5 * dt * a
    best_t, best_dv = sgn * best_t, sgn * best_dv
    if track_n:
        return best_t, best_dx, best_dv, (np.array(track_t), np.array(track_d).T)
    return best_t, best_dx, best_dv


def bplane_basis(vrel_mean, xs):
    """e1 along the mean relative velocity; e2 toward the Galactic north pole (perp. to e1)."""
    e1 = vrel_mean / np.linalg.norm(vrel_mean)
    up = np.array([0.0, 0.0, 1.0])
    e2 = up - e1 * (up @ e1)
    e2 /= np.linalg.norm(e2)
    e3 = np.cross(e1, e2)
    return e1, e2, e3


def summarize(t, p):
    d = np.linalg.norm(p, axis=1)
    q = lambda a: dict(zip(["p2.5", "p16", "p50", "p84", "p97.5"], np.percentile(a, [2.5, 16, 50, 84, 97.5]).round(5).tolist()))
    return {"d_min_pc": q(d), "d_min_ly": q(d * PC_LY), "t_min_Myr": q(t),
            "frac_closer_than_proxima_today": float(np.mean(d < PROXIMA_PC))}


def main():
    below_normal_priority()
    out = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else HERE   # optional: another star's folder
    rng = np.random.default_rng(SEED)
    row, mean, cov, rv, rv_err = load_star(folder=out)

    s = draw(mean, cov, rv, rv_err, N_LINEAR, rng)
    x, v, xs, vs = galactocentric(s)
    t_lin, p_lin, dv_lin = linear_perihelion(x - xs, v - vs)

    bias = float(row["tentative_parallax_bias"])
    s_b = draw(mean, cov, rv, rv_err, N_LINEAR, rng, parallax_shift=bias)
    xb, vb, _, _ = galactocentric(s_b)
    t_b, p_b, _ = linear_perihelion(xb - xs, vb - vs)

    idx = np.arange(N_GALAXY)                         # same draws as the first N_GALAXY linear ones
    vrel = np.median(np.linalg.norm(v - vs, axis=1))                # pc/Myr
    t_end = max(3.5, float(np.percentile(t_lin, 99.5)) * 1.4 + 0.1)
    import parallel as P
    t_gal, p_gal, dv_gal, (track_t, track_d) = P.galaxy_perihelion_par(
        x[idx], v[idx], xs, vs, t_end=t_end, track_n=300, track_every=max(1, round(5 * 34.4 / vrel)))

    # third model: every known source of uncertainty (separate RNG so the runs above are unchanged)
    sys.path.insert(0, str(HERE.parent / "encounters-100pc"))
    import effects
    t_full_end = float(np.percentile(t_gal, 97.5)) * 1.35 + 0.05
    _, t_full, p_full, ex = P.perihelia_par(row, N_FULL, SEED + 11, t_full_end, full=True,
                                            track_n=300, track_every=max(1, round(5 * 34.4 / vrel)))

    e1, e2, e3 = bplane_basis((v - vs).mean(0), xs)
    np.savez_compressed(
        out / "samples.npz",
        t_lin=t_lin, p_lin=p_lin, t_gal=t_gal, p_gal=p_gal, t_bias=t_b, p_bias=p_b,
        x0=(x - xs), v_rel=(v - vs), e1=e1, e2=e2, e3=e3,
        plx=s["plx"], rv=s["rv"], track_t=track_t, track_d=track_d,
        t_full=t_full, p_full=p_full, track_full_t=ex["track_t"], track_full_d=ex["track_d"],
    )
    res = {
        "source_id": int(row["source_id"]),
        "n_linear": N_LINEAR, "n_galaxy": N_GALAXY, "n_full": N_FULL, "seed": SEED,
        "inputs": {"parallax_mas": float(row["parallax"]), "parallax_error": float(row["parallax_error"]),
                   "pmra": float(row["pmra"]), "pmdec": float(row["pmdec"]),
                   "radial_velocity_kms": rv, "radial_velocity_error": rv_err,
                   "tentative_parallax_bias_mas": bias, "ruwe": float(row["ruwe"])},
        "linear": summarize(t_lin, p_lin),
        "galaxy_potential": summarize(t_gal, p_gal),
        "all_known_effects": summarize(t_full, p_full),
        "linear_parallax_bias_corrected": summarize(t_b, p_b),
        "v_rel_kms_median": float(np.median(np.linalg.norm(v - vs, axis=1)) / KMS),
    }
    (out / "results.json").write_text(json.dumps(res, indent=2))
    print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()
