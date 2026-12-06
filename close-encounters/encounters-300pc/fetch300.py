"""Stage 0: DR4 stars within 300 pc with an RV whose straight-line perihelion is < 10 pc
within +-20 Myr, filtered on the server (all columns returned).

Heliocentric straight line: d_min = d * v_t / v and t_min = -d * v_r / v^2
(d = 1000/parallax pc, v_t = 4.74047 pm / parallax km/s; 1 pc/(km/s) = 0.9778 Myr).
The 10 pc / 20 Myr window is generous so the Galactic-potential integration in the
next stage can move stars in or out (cf. Bailer-Jones et al. 2018, who also prefilter
on straight-line motion). Numeric quality cuts are applied here as well; the
unreliable_astrometry flag is applied client-side.
"""
import sys
from pathlib import Path

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE.parent / "gaia-dr4-3619192060701871872"))
import parallel as P  # noqa: E402
from astropy.table import vstack  # noqa: E402

PLX_MIN = 1000 / 300
adql = f"""
SELECT * FROM gaiadr4.gaia_source
WHERE parallax > {PLX_MIN} AND radial_velocity IS NOT NULL
  AND ruwe < 1.4 AND parallax_over_error > 10 AND rv_expected_sig_to_noise >= 10
  AND (1000.0 / parallax) * (4.74047 * pm / parallax)
      / SQRT(POWER(4.74047 * pm / parallax, 2) + POWER(radial_velocity, 2)) < 10
  AND ABS((1000.0 / parallax) * radial_velocity
      / (POWER(4.74047 * pm / parallax, 2) + POWER(radial_velocity, 2))) < 20.45
"""
# eight RA slices run at once on the server
edges = range(0, 361, 45)
t = vstack(P.query_many([adql + f"  AND ra >= {a} AND ra < {b}" for a, b in zip(edges, edges[1:])], queue="2h"))
t.write(HERE / "prefilter_300pc.ecsv", format="ascii.ecsv", overwrite=True)
print(len(t), "rows")
