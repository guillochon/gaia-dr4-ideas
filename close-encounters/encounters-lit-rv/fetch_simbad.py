"""Stage 0 of the literature-RV supplement: SIMBAD objects that could pass near the Sun.

Every SIMBAD object with parallax > 3.333 mas (300 pc), a proper motion and an adopted radial
velocity whose straight-line closest approach is < 10 pc within +-20 Myr (the same prefilter as
../encounters-300pc/fetch300.py), with its Gaia DR3 identifier. SIMBAD's adopted RV is a
literature compilation (Gaia DR2/DR3, APOGEE, LAMOST, RAVE, GALAH, individual papers), with a
quality grade and bibcode. Writes simbad_prefilter.ecsv.

Uses the Harvard SIMBAD TAP mirror (the CDS endpoint was down). oid is not selected: its 64-bit
values overflow astropy's VOTable parser on Windows.
"""
from pathlib import Path

import sys

import pyvo

HERE = Path(__file__).parent
# optional arguments: output folder, distance limit in pc (default: this folder, 300)
DIR = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else HERE
MAX_PC = float(sys.argv[2]) if len(sys.argv) > 2 else 300.0
VT = "(4.74047 * SQRT(b.pmra*b.pmra + b.pmdec*b.pmdec) / b.plx_value)"
ADQL = f"""SELECT b.main_id, b.ra, b.dec, b.plx_value, b.plx_err, b.plx_bibcode, b.pmra, b.pmdec, b.pm_err_maj,
 b.pm_err_min, b.pm_bibcode, b.rvz_radvel, b.rvz_err, b.rvz_qual, b.rvz_type, b.rvz_bibcode, b.otype, b.sp_type,
 i.id AS gaia_id
 FROM basic AS b LEFT OUTER JOIN ident AS i ON i.oidref = b.oid AND i.id LIKE 'Gaia DR3 %'
 WHERE b.plx_value > {1000 / MAX_PC:.4f} AND b.rvz_radvel IS NOT NULL AND b.pmra IS NOT NULL AND b.pmdec IS NOT NULL
 AND (1000.0/b.plx_value) * {VT} / SQRT({VT}*{VT} + b.rvz_radvel*b.rvz_radvel) < 10
 AND ABS((1000.0/b.plx_value) * b.rvz_radvel / ({VT}*{VT} + b.rvz_radvel*b.rvz_radvel)) < 20.45"""


def main():
    svc = pyvo.dal.TAPService("https://simbad.harvard.edu/simbad/sim-tap")
    t = svc.search(ADQL, maxrec=200000).to_table()
    DIR.mkdir(parents=True, exist_ok=True)
    t.write(DIR / "simbad_prefilter.ecsv", format="ascii.ecsv", overwrite=True)
    print(len(t), "rows")


if __name__ == "__main__":
    main()
