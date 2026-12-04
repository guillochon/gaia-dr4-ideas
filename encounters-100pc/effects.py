"""'All known effects' Monte Carlo for a stellar encounter with the Sun.

Each draw gets its own realisation of every uncertainty we know how to model, and its own
copy of the Sun, so star and Sun always feel the same Galaxy:

  meas       astrometric (6x6 covariance) and RV errors, inflated by INFLATE (Gaia
             uncertainties are known to be underestimated by ~10-30% for bright stars;
             El-Badry, Rix & Heintz 2021; Maiz Apellaniz 2022)
  gaia_sys   Gaia systematics shared by a whole release: parallax zero point (DR4
             tentative_parallax_bias, +-50%), proper-motion reference-frame spin
             (+-0.01 mas/yr per component) and RV zero point (+-0.2 km/s)
  grav_z     gravitational redshift minus convective blueshift, which Gaia RVs are not
             corrected for: +0.5 +- 0.2 km/s for dwarfs, +0.05 for giants (subtracted)
  potential  Milky Way model parameters: disc mass +-10%, disc scale height +-15%,
             halo mass +-20% (the local midplane density varies by about +-15% as a result)
  clouds     the nearby molecular cloud complexes as point masses, masses log-normal
             (factor ~2), distances +-10%, moving with the local standard of rest
             +- 5 km/s per component
  field      encounters with unseen field stars (incl. brown dwarfs and white dwarfs)
             within B_MAX: impulse kicks to the star and, independently, to the Sun.
             n = 0.12 pc^-3, Chabrier-like masses, relative velocities Maxwellian with
             sigma = 30 km/s, flux-weighted
  sun_grav   the Sun's own pull on the star (gravitational focusing)

Not modelled: unresolved companions (orbital motion biases the measured velocity; screen
with RUWE and the RV scatter), mass loss, non-axisymmetric Galaxy (bar, spiral arms).
"""
import numpy as np

import simulate as S

INFLATE = 1.2
ALL = ("meas", "gaia_sys", "grav_z", "potential", "clouds", "field", "sun_grav")
# name, l, b (deg), distance (pc), mass (Msun)
CLOUDS = [
    ("Ophiuchus", 353, 17, 140, 1e4), ("Lupus", 340, 15, 155, 1e4), ("Taurus", 172, -15, 140, 2e4),
    ("Chamaeleon", 300, -16, 190, 1e4), ("Corona Australis", 0, -19, 150, 5e3), ("Perseus", 160, -20, 295, 3e4),
    ("Aquila Rift/Serpens", 28, 3, 260, 1e5), ("Orion A+B", 209, -18, 420, 2e5),
    ("Cepheus Flare", 110, 15, 350, 2e4), ("Musca/Cha III", 301, -9, 180, 5e3),
]
SUN_PEC = np.array([11.1, 12.24, 7.25])         # km/s, Schoenrich, Binney & Dehnen 2010 (U toward GC = +x)
N_FIELD = 0.12                                   # pc^-3
SIG_FIELD = 30.0                                 # km/s per component, relative
B_MAX = 1.0                                      # pc


def _draw_astrometry(row, n, rng, on, astro_inflate=1.0):
    _, mean, cov, rv, rv_err = S.load_star(row)
    f = INFLATE if "meas" in on else 1.0
    a = rng.multivariate_normal(mean, cov * (f * astro_inflate) ** 2, size=n)
    if astro_inflate > 1:
        # inflated errors can make the parallax insignificant: redraw parallaxes below a fifth of the
        # nominal (more than 5x the distance), i.e. a truncated distribution
        for _ in range(100):
            bad = a[:, 2] < 0.2 * mean[2]
            if not bad.any():
                break
            a[bad] = rng.multivariate_normal(mean, cov * (f * astro_inflate) ** 2, size=int(bad.sum()))
        a[:, 2] = np.maximum(a[:, 2], 0.2 * mean[2])
    plx, pmra, pmdec = a[:, 2], a[:, 3], a[:, 4]
    rvs = rng.normal(rv, rv_err * f, n)
    if "gaia_sys" in on:
        bias = float(row["tentative_parallax_bias"]) if "tentative_parallax_bias" in row.colnames else -0.02
        if not np.isfinite(bias):
            bias = -0.02
        plx = plx - rng.normal(bias, 0.5 * abs(bias) + 0.005, n)
        pmra = pmra + rng.normal(0, 0.01, n)
        pmdec = pmdec + rng.normal(0, 0.01, n)
        rvs = rvs + rng.normal(0, 0.2, n)
    if "grav_z" in on:
        M_G = float(row["phot_g_mean_mag"]) + 5 * np.log10(float(row["parallax"]) / 100)
        dwarf = M_G > 3.0
        rvs = rvs - (rng.normal(0.5, 0.2, n) if dwarf else rng.normal(0.05, 0.03, n))
    return dict(ra=a[:, 0], dec=a[:, 1], plx=plx, pmra=pmra, pmdec=pmdec, rv=rvs)


def _cloud_setup(n, rng, on, xs, vs):
    from astropy.coordinates import SkyCoord, Galactocentric
    import astropy.units as u
    if "clouds" not in on:
        return None
    k = len(CLOUDS)
    l = np.array([c[1] for c in CLOUDS], float)
    b = np.array([c[2] for c in CLOUDS], float)
    d = np.array([c[3] for c in CLOUDS], float)[None, :] * rng.normal(1, 0.1, (n, k))
    m = np.array([c[4] for c in CLOUDS], float)[None, :] * np.exp(rng.normal(0, 0.7, (n, k)) - 0.245)
    c = SkyCoord(l=np.repeat(l[None], n, 0).ravel() * u.deg, b=np.repeat(b[None], n, 0).ravel() * u.deg,
                 distance=d.ravel() * u.pc, frame="galactic").transform_to(Galactocentric())
    pos = np.stack([c.x.to_value(u.pc), c.y.to_value(u.pc), c.z.to_value(u.pc)], -1).reshape(n, k, 3)
    v_lsr = vs - SUN_PEC * S.KMS
    vel = v_lsr[None, None, :] + rng.normal(0, 5, (n, k, 3)) * S.KMS
    return pos, vel, m


def _accel(x, pars):
    """Bulge + per-body disc/halo parameters. x: (B,3); pars arrays of length B."""
    X, Y, Z = x[:, 0], x[:, 1], x[:, 2]
    R2 = X * X + Y * Y
    r2 = R2 + Z * Z
    r = np.sqrt(r2)
    zb = np.sqrt(Z * Z + pars["b"] ** 2)
    D = (R2 + (pars["a"] + zb) ** 2) ** 1.5
    f = -S.G * pars["Md"] / D
    ax, ay, az = f * X, f * Y, f * Z * (pars["a"] + zb) / zb
    f = -S.G * S.PL["M"] / (r2 + S.PL["b"] ** 2) ** 1.5
    ax, ay, az = ax + f * X, ay + f * Y, az + f * Z
    s = r / S.NFW["rs"]
    f = -S.G * pars["Mh"] * (np.log1p(s) - s / (1 + s)) / r ** 3
    return np.stack([ax + f * X, ay + f * Y, az + f * Z], -1)


def _field_kicks(nb, t_end, dt, rng):
    """Pre-drawn impulse kicks for nb bodies: (step index, body index, dv[3])."""
    v_mean = 2 * SIG_FIELD * np.sqrt(2 / np.pi) * S.KMS
    lam = N_FIELD * np.pi * B_MAX ** 2 * v_mean * t_end
    cnt = rng.poisson(lam, nb)
    tot = int(cnt.sum())
    body = np.repeat(np.arange(nb), cnt)
    t = rng.uniform(0, t_end, tot)
    v = SIG_FIELD * np.sqrt(2 * rng.gamma(2.0, 1.0, tot)) * S.KMS          # flux-weighted Maxwellian
    bimp = B_MAX * np.sqrt(rng.uniform(0, 1, tot))
    mass = np.clip(10 ** rng.normal(np.log10(0.25), 0.55, tot), 0.012, 5.0)
    u_ = rng.normal(size=(tot, 3)); u_ /= np.linalg.norm(u_, axis=1)[:, None]        # perturber direction
    w = rng.normal(size=(tot, 3)); w -= u_ * np.einsum("ij,ij->i", w, u_)[:, None]
    w /= np.linalg.norm(w, axis=1)[:, None]                                          # impact direction
    dv = (2 * S.G * mass / (bimp * v))[:, None] * w
    step = np.minimum((t / dt).astype(int), int(round(t_end / dt)))
    o = np.argsort(step)
    return step[o], body[o], dv[o]


def perihelia(row, n, rng, t_end, on=ALL, dt=None, full=False, track_n=0, track_every=5, backward=False,
              astro_inflate=1.0):
    """Closest approach distance (pc) and time (Myr) for n draws with the effects in `on`.

    full=True returns (d, t, dx, extra): dx is each draw's star-minus-Sun vector at perihelion
    (pc, Galactocentric axes) and extra holds the initial relative velocities and, if track_n,
    the star-Sun distance of the first track_n draws every track_every steps.
    backward=True integrates into the past (all velocities reversed; times come back negative).
    astro_inflate scales the astrometric errors only (not the RV), e.g. by RUWE for a likely binary.
    """
    on = set(on)
    s = _draw_astrometry(row, n, rng, on, astro_inflate)
    x, v, xs, vs = S.galactocentric(s)
    dt = dt or min(0.002, t_end / 1500)
    nsteps = int(round(t_end / dt))
    one = np.ones(n)
    if "potential" in on:
        md, bb, mh = rng.normal(1, 0.10, n), rng.normal(1, 0.15, n), rng.normal(1, 0.20, n)
    else:
        md = bb = mh = one
    pars1 = dict(Md=S.MN["M"] * md, a=S.MN["a"] * one, b=S.MN["b"] * bb, Mh=S.NFW["M"] * mh)
    pars = {k: np.concatenate([p, p]) for k, p in pars1.items()}     # stars first, then their Suns
    pos = np.vstack([x, np.repeat(xs[None], n, 0)])
    sgn = -1.0 if backward else 1.0
    vel = sgn * np.vstack([v, np.repeat(vs[None], n, 0)])
    cl = _cloud_setup(n, rng, on, xs, vs)
    if cl is not None and backward:
        cl = (cl[0], -cl[1], cl[2])
    kicks = _field_kicks(2 * n, t_end, dt, rng) if "field" in on else None
    if kicks is not None:
        kb = np.searchsorted(kicks[0], np.arange(nsteps + 2))

    def acc(p, tt):
        a = _accel(p, pars)
        if cl is not None:
            cpos = cl[0] + cl[1] * tt                                  # (n,K,3)
            cp = np.concatenate([cpos, cpos])                          # (2n,K,3)
            cm = np.concatenate([cl[2], cl[2]])
            r = p[:, None, :] - cp
            a -= S.G * np.einsum("bk,bkj->bj", cm / np.einsum("bkj,bkj->bk", r, r) ** 1.5, r)
        if "sun_grav" in on:
            r = p[:n] - p[n:]
            a[:n] -= S.G * r / np.einsum("ij,ij->i", r, r)[:, None] ** 1.5
        return a

    best_d = np.full(n, np.inf)
    best_t = np.zeros(n)
    best_dx = np.zeros((n, 3))
    v_rel0 = sgn * (vel[:n] - vel[n:])
    tr_t, tr_d = [], []
    a = acc(pos, 0.0)
    for k in range(nsteps + 1):
        dx, dv = pos[:n] - pos[n:], vel[:n] - vel[n:]
        tau = np.clip(-np.einsum("ij,ij->i", dx, dv) / np.einsum("ij,ij->i", dv, dv), -dt, dt)
        pp = dx + dv * tau[:, None]
        d = np.linalg.norm(pp, axis=1)
        m = d < best_d
        best_d[m], best_t[m] = d[m], k * dt + tau[m]
        if full:
            best_dx[m] = pp[m]
            if track_n and k % track_every == 0:
                tr_t.append(k * dt)
                tr_d.append(np.linalg.norm(dx[:track_n], axis=1))
        if kicks is not None and kb[k + 1] > kb[k]:
            sl = slice(kb[k], kb[k + 1])
            np.add.at(vel, kicks[1][sl], kicks[2][sl])
        vel += 0.5 * dt * a
        pos += dt * vel
        a = acc(pos, (k + 1) * dt)
        vel += 0.5 * dt * a
    best_t = sgn * best_t
    if full:
        extra = {"v_rel0": v_rel0}
        if track_n:
            extra["track_t"], extra["track_d"] = sgn * np.array(tr_t), np.array(tr_d).T
        return best_d, best_t, best_dx, extra
    return best_d, best_t
