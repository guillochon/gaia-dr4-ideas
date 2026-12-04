"""Stage 0 of the 600 pc survey: the same server-side prefilter as ../encounters-300pc/fetch300.py
(DR4 RV, ruwe < 1.4, parallax_over_error > 10, rv_expected_sig_to_noise >= 10, straight-line
closest approach < 10 pc within +-20 Myr), for the 300-600 pc shell only. The rows are stacked
with ../encounters-300pc/prefilter_300pc.ecsv into prefilter_600pc.ecsv.
"""
import sys
from pathlib import Path

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE.parent / "gaia-dr4-3619192060701871872"))
import parallel as P  # noqa: E402
from astropy.table import Table, vstack  # noqa: E402

PLX_MIN, PLX_MAX = 1000 / 600, 1000 / 300
adql = f"""
SELECT * FROM gaiadr4.gaia_source
WHERE parallax > {PLX_MIN} AND parallax <= {PLX_MAX} AND radial_velocity IS NOT NULL
  AND ruwe < 1.4 AND parallax_over_error > 10 AND rv_expected_sig_to_noise >= 10
  AND (1000.0 / parallax) * (4.74047 * pm / parallax)
      / SQRT(POWER(4.74047 * pm / parallax, 2) + POWER(radial_velocity, 2)) < 10
  AND ABS((1000.0 / parallax) * radial_velocity
      / (POWER(4.74047 * pm / parallax, 2) + POWER(radial_velocity, 2))) < 20.45
"""
shell = HERE / "prefilter_shell_300_600pc.ecsv"
if not shell.exists():                 # cached: delete it to fetch again
    edges = range(0, 361, 45)
    t = vstack(P.query_many([adql + f"  AND ra >= {a} AND ra < {b}" for a, b in zip(edges, edges[1:])], queue="2h"),
               metadata_conflicts="silent")
    t.write(shell, format="ascii.ecsv", overwrite=True)
t = Table.read(shell)
inner = Table.read(HERE.parent / "encounters-300pc" / "prefilter_300pc.ecsv")
print(len(inner), "rows within 300 pc,", len(t), "in the 300-600 pc shell")
vstack([inner, t], metadata_conflicts="silent").write(HERE / "prefilter_600pc.ecsv", format="ascii.ecsv", overwrite=True)
