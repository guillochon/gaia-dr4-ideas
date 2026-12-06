"""Supplement to the 300 pc DR4 survey: stars whose radial velocity comes from the literature.

The DR4 survey (../encounters-300pc) needs a DR4 RV with S/N >= 10 and clean astrometry, so it
misses stars like Scholz's Star (no DR4 RV, RUWE 35). Here:

1. simbad_prefilter.ecsv (fetch_simbad.py): every SIMBAD object with parallax > 3.333 mas, a
   proper motion and a radial velocity (SIMBAD's adopted value, i.e. a literature compilation),
   whose straight-line closest approach is < 10 pc within 20 Myr. 6,561 rows.
2. Drop stars already in the DR4 survey sample (they have a good DR4 RV).
3. Astrometry: the DR4 row when its parallax/error > 10 (whatever its RUWE; flagged),
   otherwise SIMBAD's (Gaia DR2/EDR3 or Hipparcos) if that has parallax/error > 10. Stars whose
   DR4 parallax differs from SIMBAD's by > 50% and > 5 sigma are dropped (one solution is wrong). RV: SIMBAD's, with its error (2 km/s if missing).
4. Integrate each star with the Sun through the Galactic potential, 20 Myr both ways; keep
   closest approaches < 3 pc whose RV has an error < 5 km/s (and SIMBAD quality A-C if it is a
   Gaia DR2/DR3 value) and no
   contradiction from a DR4 RV (|difference| > 5 km/s + 3 sigma). Quasars and galaxies
   (redshifts and noise parallaxes) are dropped first, as are |RV| > 600 km/s. Writes lit_ranked.ecsv and lit_dr4_rows.ecsv (the DR4 rows used).
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.table import Table

HERE = Path(__file__).parent
# optional arguments: working folder (holds simbad_prefilter.ecsv; default this one) and the DR4
# survey folder whose sample is excluded (default ../encounters-300pc)
DIR = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else HERE
SURVEY = Path(sys.argv[2]).resolve() if len(sys.argv) > 2 else HERE.parent / "encounters-300pc"
sys.path.insert(0, str(HERE.parent / "gaia-dr4-3619192060701871872"))
import simulate as S  # noqa: E402
import parallel as P  # noqa: E402

T_MAX, KEEP_PC = 20.0, 3.0
GAIA_RV = {"2018yCat.1345....0G": "Gaia DR2", "2022yCat.1355....0G": "Gaia DR3", "2018A&A...616A...7S": "Gaia DR2"}


def main():
    S.below_normal_priority()
    sb = Table.read(DIR / "simbad_prefilter.ecsv").to_pandas()
    sb["gaia"] = sb.gaia_id.map(lambda s: int(str(s).split()[-1]) if str(s).startswith("Gaia DR3") else -1)
    sb = sb.drop_duplicates("main_id")
    # SIMBAD's prefilter lets in quasars and galaxies (rvz is a redshift, the Gaia parallax noise):
    # keep stellar velocities and object types only
    extragal = sb.otype.astype(str).str.strip().isin(["QSO", "Q?", "AGN", "AG?", "Sy1", "Sy2", "SyG", "BLL", "Bla", "G",
                                                      "G?", "GiG", "GiC", "EmG", "SBG", "LSB", "rG", "H2G", "bCG", "IG", "PaG", "ClG"])
    # white dwarfs too: their spectral line shifts are mostly gravitational redshift
    wd = sb.otype.astype(str).str.contains("WD") | sb.sp_type.astype(str).str.startswith(("D", "WD"))
    sb = sb[(sb.rvz_radvel.abs() < 600) & ~extragal & ~wd].reset_index(drop=True)
    print(f"{len(sb)} SIMBAD stars after dropping extragalactic objects and |RV| > 600 km/s")
    # system entries duplicate their components
    sb = sb[(sb.otype.astype(str).str.strip() != "**") & ~sb.main_id.isin(["* alf Cen"])].reset_index(drop=True)

    # DR3 ids -> DR4 ids: most are the same, but some sources were renumbered (Barnard's Star, ...)
    dr3 = sorted({int(g) for g in sb.gaia if g > 0})
    mcache = DIR / "lit_dr3_to_dr4.ecsv"
    if mcache.exists():
        mp = Table.read(mcache)
    else:
        from astropy.table import vstack
        mp = vstack(P.query_many([
            "SELECT source_id, dr3_source_id FROM gaiadr4.dr3_neighbourhood WHERE probable_match = 'True' "
            f"AND dr3_source_id IN ({','.join(map(str, dr3[i:i + 500]))})" for i in range(0, len(dr3), 500)]),
            metadata_conflicts="silent")
        mp.write(mcache, format="ascii.ecsv", overwrite=True)
    to4 = {int(a): int(b) for b, a in zip(mp["source_id"], mp["dr3_source_id"])}
    sb["gaia"] = sb.gaia.map(lambda g: to4.get(int(g), int(g)) if g > 0 else -1)
    print(f"{sum(1 for k, v in to4.items() if k != v)} DR3 ids renumbered in DR4")

    pre = next(SURVEY.glob("prefilter_*pc.ecsv"))
    max_pc = float(pre.stem.split("_")[1][:-2])
    dr4 = Table.read(pre)
    unrel = np.asarray(dr4["unreliable_astrometry"]).astype(str) == "True"
    M_G = np.asarray(dr4["phot_g_mean_mag"], float) + 5 * np.log10(np.asarray(dr4["parallax"], float) / 100)
    in_survey = set(np.asarray(dr4["source_id"])[~unrel & ~((np.asarray(dr4["bp_rp"], float) < 1.0) & (M_G > 10))].tolist())
    sb = sb[~sb.gaia.isin(in_survey)].reset_index(drop=True)
    print(f"{len(sb)} SIMBAD stars not in the DR4 survey sample")

    ids = [int(g) for g in sb.gaia if g > 0]
    cache = DIR / "lit_dr4_rows.ecsv"
    if cache.exists():                                  # delete it to fetch again
        d4 = Table.read(cache)
    else:
        from astropy.table import vstack
        rows = P.query_many([f"SELECT * FROM gaiadr4.gaia_source WHERE source_id IN ({','.join(map(str, ids[i:i + 500]))})"
                             for i in range(0, len(ids), 500)])
        d4 = vstack(rows, metadata_conflicts="silent")
        d4 = d4[np.isfinite(np.asarray(d4["parallax"].filled(np.nan), float))]
        d4.write(cache, format="ascii.ecsv", overwrite=True)
    g = d4.to_pandas()[["source_id", "ra", "dec", "parallax", "parallax_error", "pmra", "pmdec", "ruwe",
                        "unreliable_astrometry", "phot_g_mean_mag", "bp_rp", "radial_velocity", "rv_expected_sig_to_noise"]]
    g.columns = ["gaia", "ra4", "dec4", "plx4", "eplx4", "pmra4", "pmdec4", "ruwe", "unrel4", "G", "bp_rp", "rv_dr4", "rv_sn_dr4"]
    m = sb.merge(g, on="gaia", how="left")
    # DR4 astrometry only where its parallax is significant (a few SIMBAD Gaia ids point to DR4
    # solutions with negative or meaningless parallaxes); otherwise SIMBAD's
    # parallax/error > 10, as in the DR4 survey
    plx_floor = 750 / max_pc                           # 2.5 mas for the 300 pc survey
    use4 = (m.plx4 / m.eplx4 > 10) & (m.plx4 > plx_floor)
    # a DR4 parallax grossly different from SIMBAD's (> 50% and > 5 sigma) means one of them is a
    # wrong solution, e.g. UCAC4 323-037188: 46 mas in DR2, 0.36 mas in DR4. (Differences of a
    # few per cent are common for astrometric binaries such as Scholz's Star, 157 vs 149 mas, and
    # are kept; those stars use the DR4 solution and are flagged by their RUWE.)
    contra = (m.plx4.notna() & ((m.plx4 - m.plx_value).abs() > 5 * np.hypot(m.eplx4, m.plx_err.fillna(0)))
              & ((m.plx4 - m.plx_value).abs() > 0.5 * m.plx_value))
    print(f"{int(contra.sum())} stars dropped: DR4 parallax contradicts SIMBAD's")
    m = m[(use4 | (m.plx_value / m.plx_err > 10)) & ~contra].reset_index(drop=True)
    use4 = (m.plx4 / m.eplx4 > 10) & (m.plx4 > plx_floor)
    m["astrometry"] = np.where(use4, "Gaia DR4", "SIMBAD: " + m.plx_bibcode.astype(str))
    s = dict(ra=np.where(use4, m.ra4, m.ra), dec=np.where(use4, m.dec4, m.dec), plx=np.where(use4, m.plx4, m.plx_value),
             pmra=np.where(use4, m.pmra4, m.pmra), pmdec=np.where(use4, m.pmdec4, m.pmdec), rv=m.rvz_radvel.to_numpy(float))
    x, v, xs, vs = S.galactocentric(s)
    t_lin, p_lin, _ = S.linear_perihelion(x - xs, v - vs)
    m["plx"], m["dist_pc"], m["t_lin_Myr"], m["d_lin_pc"] = s["plx"], 1000 / s["plx"], t_lin, np.linalg.norm(p_lin, axis=1)
    m["rv_source"] = m.rvz_bibcode.map(lambda b: GAIA_RV.get(str(b), str(b)))
    m["t_gal_Myr"], m["d_gal_pc"] = np.nan, np.nan
    for backward in (False, True):
        idx = np.flatnonzero(((m.t_lin_Myr < 0) == backward).to_numpy() & (m.d_lin_pc < 10).to_numpy())
        tg, pg, _ = P.galaxy_perihelion_par(x[idx], v[idx], xs, vs, t_end=T_MAX, dt=0.004, backward=backward)
        m.loc[m.index[idx], "t_gal_Myr"] = tg
        m.loc[m.index[idx], "d_gal_pc"] = np.linalg.norm(pg, axis=1)
        print(f"{'past' if backward else 'future'}: integrated {len(idx)}")
    edge = m.t_gal_Myr.abs() > T_MAX - 0.05
    # RV quality: SIMBAD grade A-C with a quoted error < 5 km/s, and not contradicted by DR4
    # (SIMBAD's grade matters for Gaia DR2/DR3 values, where D/E marks the noisy ones; literature
    #  RVs are often graded D despite small errors, e.g. Scholz's Star)
    gaia_rv = m.rv_source.str.startswith("Gaia")
    grade = m.rvz_qual.astype(str).str.strip()
    # an error of ~0 means none was given: then only SIMBAD grades A/B are trusted
    rv_ok = ((m.rvz_err > 0.05) | grade.isin(["A", "B"])) & (m.rvz_err.fillna(99) < 5) & (~gaia_rv | grade.isin(["A", "B", "C"]))
    clash = m.rv_dr4.notna() & ((m.rvz_radvel - m.rv_dr4).abs() > 5 + 3 * m.rvz_err.fillna(0))
    m["rv_clash_dr4"] = clash
    print(f"RV quality: {int(rv_ok.sum())} of {len(m)} pass grade/error; {int((rv_ok & clash).sum())} of those contradicted by DR4")
    good = m[(m.d_gal_pc < KEEP_PC) & ~edge & rv_ok & ~clash].sort_values("d_gal_pc").copy()
    good["d_gal_ly"] = good.d_gal_pc * S.PC_LY
    keep = ["main_id", "gaia", "otype", "sp_type", "dist_pc", "astrometry", "ruwe", "unrel4", "G", "bp_rp",
            "rvz_radvel", "rvz_err", "rvz_qual", "rv_source", "rv_dr4", "rv_sn_dr4",
            "t_lin_Myr", "d_lin_pc", "t_gal_Myr", "d_gal_pc", "d_gal_ly",
            "ra", "dec", "plx_value", "plx_err", "pmra", "pmdec", "pm_err_maj", "pm_err_min"]
    good = good[keep]
    good["unrel4"] = good.unrel4.astype(str)
    Table.from_pandas(good).write(DIR / "lit_ranked.ecsv", format="ascii.ecsv", overwrite=True)
    with pd.option_context("display.width", 250, "display.max_columns", 30, "display.max_colwidth", 22):
        cols = ["main_id", "gaia", "dist_pc", "astrometry", "ruwe", "rvz_radvel", "rvz_err", "rvz_qual", "rv_source",
                "rv_dr4", "t_gal_Myr", "d_gal_pc", "d_lin_pc"]
        print(f"\n{len(good)} with closest approach < {KEEP_PC} pc")
        print(good[cols].head(40).round(3).to_string(index=False))


if __name__ == "__main__":
    main()
