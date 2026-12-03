"""Fetch the full Gaia DR4 gaia_source row for one star from Gaia@AIP.

Token: GAIA_AIP in the environment or ../.env. Pattern borrowed from
cepheid-internet/src/stage0_build_targets.py (_aip_query).
"""
import os, sys
from pathlib import Path

import pyvo, requests

SOURCE_ID = 3619192060701871872
HERE = Path(__file__).parent


def token() -> str:
    if os.environ.get("GAIA_AIP"):
        return os.environ["GAIA_AIP"].strip()
    for line in (HERE.parent / ".env").read_text().splitlines():
        if line.startswith("GAIA_AIP="):
            return line.split("=", 1)[1].strip().strip('"').strip("'")
    sys.exit("GAIA_AIP not set")


def query(adql: str, queue: str = "2h"):
    sess = requests.Session()
    sess.headers["Authorization"] = "Token " + token()
    svc = pyvo.dal.TAPService("https://gaia.aip.de/tap", session=sess)
    job = svc.submit_job(adql, language="ADQL", maxrec=svc.hardlimit, queue=queue)
    try:
        job.run()
        job.wait(phases=["COMPLETED", "ERROR", "ABORTED"], timeout=3 * 3600)
        job.raise_if_error()
        return job.fetch_result().to_table()
    finally:
        try:
            job.delete()
        except Exception:
            pass


if __name__ == "__main__":
    t = query(f"SELECT * FROM gaiadr4.gaia_source WHERE source_id = {SOURCE_ID}")
    if len(t) != 1:
        sys.exit(f"expected 1 row, got {len(t)}")
    out = HERE / "gaia_dr4_source.ecsv"
    t.write(out, format="ascii.ecsv", overwrite=True)
    print(f"wrote {out} ({len(t.colnames)} columns)")
