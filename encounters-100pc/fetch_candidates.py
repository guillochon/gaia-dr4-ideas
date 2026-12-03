"""Full DR4 gaia_source rows (all columns, incl. covariances and quality flags) for candidates.ecsv."""
import sys
from pathlib import Path

from astropy.table import Table, vstack

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE.parent / "gaia-dr4-3619192060701871872"))
from fetch import query  # noqa: E402

ids = [int(i) for i in Table.read(HERE / "candidates.ecsv")["source_id"]]
parts = []
for i in range(0, len(ids), 400):
    chunk = ",".join(map(str, ids[i:i + 400]))
    parts.append(query(f"SELECT * FROM gaiadr4.gaia_source WHERE source_id IN ({chunk})", queue="5m"))
    print(f"{min(i + 400, len(ids))}/{len(ids)}")
t = vstack(parts)
t.write(HERE / "candidates_full.ecsv", format="ascii.ecsv", overwrite=True)
print(len(t), "rows")
