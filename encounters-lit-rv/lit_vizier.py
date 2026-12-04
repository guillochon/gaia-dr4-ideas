"""Cross-check the literature RVs of the closest supplement candidates against VizieR catalogs.

For every star in lit_ranked.ecsv with a closest approach < CUT_PC, look for radial velocities
within 10 arcsec (catalog epochs differ, so high-proper-motion stars move a few arcsec; the
nearest match is kept) in:

  I/355/gaiadr3    Gaia DR3                   I/345/gaia2      Gaia DR2
  III/286          APOGEE DR17                J/MNRAS/506/150  GALAH DR3
  III/283          RAVE DR6                   V/164            LAMOST
  III/252          Pulkovo RV compilation     V/130            Geneva-Copenhagen Survey

Uses the Harvard VizieR mirror (the CDS endpoint was returning 404). Queries run in threads.
Writes lit_vizier.json and prints, per star, every RV found next to SIMBAD's adopted value.
"""
import json
import sys
import warnings
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy.table import Table
from astroquery.vizier import Vizier

warnings.filterwarnings("ignore")
HERE = Path(__file__).parent
DIR = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else HERE   # working folder (default this one)
CUT_PC = 1.0
SERVER = "vizier.cfa.harvard.edu"
CATS = {"I/355/gaiadr3": "Gaia DR3", "I/345/gaia2": "Gaia DR2", "III/286": "APOGEE DR17",
        "J/MNRAS/506/150": "GALAH DR3", "III/283": "RAVE DR6", "V/164": "LAMOST",
        "III/252": "Pulkovo", "V/130": "GCS"}
VEL_UCD = ("VELOC_BARYCENTER", "VELOC_HC", "spect.dopplerVeloc", "VELOC_LSR")
SKIP = ("RVamp", "e_", "s_", "sig", "RVscatter", "RVS")


def rv_columns(t):
    out = []
    for c in t.colnames:
        ucd = str(t[c].meta.get("ucd", "") or getattr(t[c], "ucd", "") or "")
        if any(k in ucd for k in VEL_UCD) and not c.startswith(SKIP) and "err" not in c.lower():
            err = next((e for e in (f"e_{c}", f"e{c}", f"{c}err", f"e_{c.lower()}") if e in t.colnames), None)
            out.append((c, err))
    return out


def one(job):
    name, ra, dec, cat = job
    v = Vizier(columns=["**", "_r"], row_limit=10, vizier_server=SERVER)
    try:
        res = v.query_region(SkyCoord(ra, dec, unit="deg"), radius=10 * u.arcsec, catalog=cat)
    except Exception as e:                       # a catalog that is down or misnamed: note it, go on
        return name, cat, None, str(e)[:80]
    found = []
    for t in res:
        if not len(t):
            continue
        t = t[np.argsort(np.asarray(t["_r"], float))]
        for c, e in rv_columns(t):
            val = t[c][0]
            if np.ma.is_masked(val) or not np.isfinite(float(val)):
                continue
            err = float(t[e][0]) if e and not np.ma.is_masked(t[e][0]) else None
            found.append({"table": t.meta.get("name", cat), "col": c, "rv": round(float(val), 2),
                          "err": None if err is None else round(err, 2), "sep_arcsec": round(float(t["_r"][0]) * (3600 if float(t["_r"][0]) < 0.01 else 1), 1)})
    return name, cat, found, None


def main():
    t = Table.read(DIR / "lit_ranked.ecsv")
    t = t[np.asarray(t["d_gal_pc"]) < CUT_PC]
    jobs = [(str(r["main_id"]), float(r["ra"]), float(r["dec"]), cat) for r in t for cat in CATS]
    with ThreadPoolExecutor(max_workers=8) as ex:
        res = list(ex.map(one, jobs))
    out = []
    for r in t:
        name = str(r["main_id"])
        hits = [(cat, f) for n, cat, f, err in res if n == name and f]
        rvs = [{"catalog": CATS[cat], **h} for cat, f in hits for h in f]
        vals = np.array([h["rv"] for h in rvs])
        rec = {"name": name, "gaia_dr4": int(r["gaia"]), "simbad_rv": float(r["rvz_radvel"]),
               "simbad_rv_err": float(r["rvz_err"]), "simbad_rv_source": str(r["rv_source"]),
               "rv_dr4": None if np.ma.is_masked(r["rv_dr4"]) or not np.isfinite(float(r["rv_dr4"])) else float(r["rv_dr4"]),
               "d_gal_pc": round(float(r["d_gal_pc"]), 3), "t_gal_Myr": round(float(r["t_gal_Myr"]), 3),
               "vizier": rvs,
               "max_abs_diff_kms": round(float(np.max(np.abs(vals - float(r["rvz_radvel"])))), 2) if len(vals) else None}
        out.append(rec)
        print(f"\n{name}  (SIMBAD {rec['simbad_rv']:+.2f} ± {rec['simbad_rv_err']:.2f} from {rec['simbad_rv_source']}; "
              f"DR4 {rec['rv_dr4']}) -> {rec['d_gal_pc']} pc at {rec['t_gal_Myr']} Myr")
        for h in rvs:
            print(f"    {h['catalog']:12s} {h['col']:8s} {h['rv']:+9.2f} ± {h['err']}   ({h['sep_arcsec']}\")")
        if not rvs:
            print("    no VizieR RV found")
    down = sorted({cat for n, cat, f, err in res if err})
    if down:
        print("\ncatalogs that failed:", down)
    (DIR / "lit_vizier.json").write_text(json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")


if __name__ == "__main__":
    main()
