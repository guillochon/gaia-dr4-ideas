"""Full DR4 gaia_source rows (all columns, incl. covariances and quality flags) for candidates.ecsv."""
import sys
from pathlib import Path

from astropy.table import Table, vstack

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE.parent / "gaia-dr4-3619192060701871872"))
import parallel as P  # noqa: E402

ids = [int(i) for i in Table.read(HERE / "candidates.ecsv")["source_id"]]
# several batches at once; the server does the work
parts = P.query_many([f"SELECT * FROM gaiadr4.gaia_source WHERE source_id IN ({','.join(map(str, ids[i:i + 400]))})"
                      for i in range(0, len(ids), 400)])
t = vstack(parts)
t.write(HERE / "candidates_full.ecsv", format="ascii.ecsv", overwrite=True)
print(len(t), "rows")
