"""Star-star encounters along the target's path.

Takes every DR4 star with parallax > 10 mas (within 100 pc) and a radial velocity,
moves it and the target on straight lines, and finds how close each one comes to
the target between now and the target's perihelion (+0.5 Myr). Then estimates
the velocity kick (impulse approximation, dv = 2GM/(b v_rel)) and the resulting
shift of the target's position at perihelion.
"""
import json
import numpy as np
import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy.table import Table
from fetch import query, HERE, SOURCE_ID
from simulate import KMS, G, PC_LY, below_normal_priority

below_normal_priority()
cache = HERE.parent / "encounters-100pc" / "dr4_rv_within_100pc.ecsv"
if cache.exists():
    t = Table.read(cache)
else:
    t = query("SELECT source_id, ra, dec, parallax, pmra, pmdec, radial_velocity, phot_g_mean_mag, bp_rp"
              " FROM gaiadr4.gaia_source WHERE parallax > 10 AND radial_velocity IS NOT NULL")
    t.write(cache, format="ascii.ecsv", overwrite=True)
print(len(t), "stars with RV within 100 pc")

A = lambda k: np.asarray(t[k], dtype=float)
c = SkyCoord(ra=A("ra") * u.deg, dec=A("dec") * u.deg, distance=(1000 / A("parallax")) * u.pc,
             pm_ra_cosdec=A("pmra") * u.mas / u.yr, pm_dec=A("pmdec") * u.mas / u.yr,
             radial_velocity=A("radial_velocity") * u.km / u.s, frame="icrs")
x = c.cartesian.xyz.to_value(u.pc).T
v = c.velocity.d_xyz.to_value(u.km / u.s).T * KMS
i0 = np.flatnonzero(np.asarray(t["source_id"]) == SOURCE_ID)[0]
xt, vt = x[i0], v[i0]
T_PERI = -(xt @ vt) / (vt @ vt)

dx, dv = x - xt, v - vt
tc = np.clip(-np.einsum("ij,ij->i", dx, dv) / np.einsum("ij,ij->i", dv, dv), 0, T_PERI + 0.5)
b = np.linalg.norm(dx + dv * tc[:, None], axis=1)
vrel = np.linalg.norm(dv, axis=1)
b[i0] = np.inf
# mass from a crude colour relation is overkill; take 1 Msun as a generous upper bound
M = 1.0
kick = 2 * G * M / (b * vrel)                     # pc/Myr
shift = kick * np.clip(T_PERI - tc, 0, None)      # pc, displacement at target perihelion
order = np.argsort(b)[:10]
rows = []
for j in order:
    rows.append(dict(source_id=int(t["source_id"][j]), b_pc=round(float(b[j]), 3),
                     t_Myr=round(float(tc[j]), 3), v_rel_kms=round(float(vrel[j] / KMS), 1),
                     G=round(float(t["phot_g_mean_mag"][j]), 2),
                     shift_at_perihelion_ly_if_1Msun=float(f"{shift[j] * PC_LY:.2e}")))
out = dict(n_stars=len(t), target_perihelion_Myr=round(float(T_PERI), 4),
           max_shift_ly_if_1Msun=float(f"{np.nanmax(shift[np.isfinite(shift)]) * PC_LY:.2e}"), closest=rows)
(HERE / "perturbers.json").write_text(json.dumps(out, indent=2))
print(json.dumps(out, indent=2))
