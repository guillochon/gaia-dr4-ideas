"""Fetch the full Gaia DR4 gaia_source row for one star from Gaia@AIP.

Token: GAIA_AIP in the environment or the repository's .env. Pattern borrowed from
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
    for env in (HERE.resolve().parent / ".env", HERE.resolve().parents[1] / ".env"):
        if not env.exists():
            continue
        for line in env.read_text().splitlines():
            if line.startswith("GAIA_AIP="):
                return line.split("=", 1)[1].strip().strip('"').strip("'")
    sys.exit("GAIA_AIP not set")


def _run(svc, adql, queue):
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


def query(adql: str, queue: str = "2h", tries: int = 5):
    """Run an async ADQL job. A busy service answers 502/503/504 at any step; then the whole
    job is resubmitted after a growing wait."""
    import time
    sess = requests.Session()
    sess.headers["Authorization"] = "Token " + token()
    svc = pyvo.dal.TAPService("https://gaia.aip.de/tap", session=sess)
    for k in range(tries):
        try:
            return _run(svc, adql, queue)
        except pyvo.dal.DALServiceError as e:
            if k == tries - 1 or not any(c in str(e) for c in ("502", "503", "504")):
                raise
            time.sleep(20 * (k + 1))


if __name__ == "__main__":
    t = query(f"SELECT * FROM gaiadr4.gaia_source WHERE source_id = {SOURCE_ID}")
    if len(t) != 1:
        sys.exit(f"expected 1 row, got {len(t)}")
    out = HERE / "gaia_dr4_source.ecsv"
    t.write(out, format="ascii.ecsv", overwrite=True)
    print(f"wrote {out} ({len(t.colnames)} columns)")
