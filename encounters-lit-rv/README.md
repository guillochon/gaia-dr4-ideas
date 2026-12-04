# Close encounters for stars the DR4 survey misses: literature radial velocities

The 300 pc survey (`../encounters-300pc`) needs a DR4 radial velocity with S/N ≥ 10 and clean astrometry (RUWE < 1.4). That misses stars like **Scholz's Star**, which has no DR4 RV (it is too faint and red for Gaia's spectrometer) and RUWE 35 (it is a close binary). This folder adds those stars back, using radial velocities from the literature.

![future](top10_encounters.png)
![past](top10_past_encounters.png)

## Pipeline

1. **`fetch_simbad.py`**: every SIMBAD object within 300 pc with a proper motion and an adopted radial velocity, prefiltered on a straight-line closest approach < 10 pc within ±20 Myr, as in the DR4 survey. That gives 6,561 objects. SIMBAD's adopted RV is a literature compilation: Gaia DR2/DR3, APOGEE, LAMOST, RAVE, GALAH and individual papers.
2. **`lit_survey.py`** cleans the list and integrates it:
   - drops quasars and galaxies (their "RV" is a redshift and their parallax noise), white dwarfs (gravitational redshift), |RV| > 600 km/s, and system entries such as "α Cen" that duplicate their components;
   - maps Gaia DR3 ids to DR4 through `gaiadr4.dr3_neighbourhood` (226 sources were renumbered, e.g. Barnard's Star) and drops the 2,300 stars already in the DR4 survey sample;
   - astrometry: the DR4 solution if its parallax/error > 10, whatever its RUWE, otherwise SIMBAD's (Gaia DR2/EDR3 or Hipparcos) if that has parallax/error > 10;
   - drops stars whose DR4 parallax differs from SIMBAD's by > 50% and > 5σ. One of the two solutions is then wrong: UCAC4 323-037188 is at 46 mas in DR2 and 0.36 mas in DR4, which would otherwise have been a 0.14 pc pass;
   - RV quality: a quoted error < 5 km/s (an error of ~0 counts only with SIMBAD grade A/B), grade A–C for Gaia DR2/DR3 values (their D/E grades mark the noisy ones), and no contradiction from a DR4 RV (> 5 km/s + 3σ apart);
   - integrates star and Sun through the Galactic potential 20 Myr both ways and keeps closest approaches < 3 pc: 91 stars, in `lit_ranked.ecsv`.
3. **`lit_vizier.py`** cross-checks the RVs of the closest ones against VizieR catalogs: Gaia DR3 and DR2, APOGEE DR17, GALAH DR3, RAVE DR6, LAMOST, the Pulkovo compilation and the Geneva-Copenhagen Survey. It uses the Harvard mirror (`lit_vizier.json`, `lit_vizier.txt`).
4. **`lit_mc.py`** runs the three models (straight line, Galactic potential, all known effects; 5,000 draws each) for every candidate with a nominal pass < 1.5 pc. It keeps the ten closest future and past passes by the "all known effects" median (`mc_top.json`, `mc_past.json`; all candidates in `*_all.json`).
   - For DR4 solutions with RUWE > 1.4 the 'all effects' model is run again with the astrometric errors multiplied by the RUWE (`d_full_ruwe_ly`). The combined figures draw it as a gray bar.
   - Ranking by the Monte Carlo matters. Several stars with DR2 astrometry have proper motions of ~0.2 mas/yr against errors of 1–1.6 mas/yr. Their nominal pass is close only because the proper motion scatters near zero; the Monte Carlo puts them at 7–13 ly.
5. **`../encounters-100pc/plot_top.py ../encounters-lit-rv 300 [--past]`** draws the figures.

## Future passes (light years; median ± half the 68% range)

| # | star | now at | astrometry (RUWE) | RV (km/s), source | straight line | potential | all known effects | when | published |
|---|---|---|---|---|---|---|---|---|---|
| 1 | UCAC4 574-064555 | 86 pc | DR4 (19) | −72.0 ± 1.4, Gaia DR2; DR3 −71.7 | 0.49 | 0.59 | **0.59 ± 0.16** | 1.16 Myr | BJ22: 0.71 pc, flagged dubious |
| 2 | Gaia DR4 3372104035275483392 | 84 pc | DR4 (1.0) | −47.5 ± 3.7, Gaia DR3; DR4 −42.1 (low S/N) | 1.72 | 1.66 | **1.60 ± 0.15** | 1.70 Myr | BJ22: 0.36 pc |
| 3 | Gaia DR4 3600338081985998080 | 40 pc | DR4 (7.5) | −37.2 ± 1.9, Gaia DR3 | 1.66 | 1.71 | **1.68 ± 0.13** | 1.03 Myr | BJ22: 0.66 pc |
| 4 | UCAC4 633-076473 | 207 pc | DR4 (3.4) | −52.0 ± 1.4, Gaia DR2; DR3 −52.5 | 4.72 | 3.21 | **2.99 ± 0.33** | 3.8 Myr | none |
| 5 | α Cen B | 1.3 pc | Hipparcos | −22.6 | 3.18 | 3.18 | **3.15 ± 0.02** | 28 kyr | well known |
| 6 | UPM J1358+2752 | 19.5 pc | DR4 | −45.3 ± 2.3, Zhang et al. 2023 (2023ApJS..264...17Z); DR4 −43.5 | 3.33 | 3.33 | **3.29 ± 0.20** | 415 kyr | none |
| 7 | G 254-29 | 5.3 pc | EDR3 | −111.5, Fouqué et al. 2018 | 3.34 | 3.34 | **3.32 ± 0.01** | 44 kyr | BB21 |
| 8 | Gaia DR4 6899603831309106560 | 135 pc | DR4 (1.1) | −52.4 ± 4.7, Gaia DR3 | 5.15 | 3.63 | **3.55 ± 0.37** | 2.46 Myr | BJ22: 0.98 pc, known binary |
| 9 | α Cen A | 1.3 pc | Hipparcos | −15.3 ± 0.2 | 3.70 | 3.70 | **3.66 ± 0.03** | 26 kyr | well known |
| 10 | Gaia DR4 2184252351930210560 | 131 pc | DR4 (1.0) | −24.1 ± 3.9, Gaia DR3 | 7.34 | 4.47 | **4.23 ± 0.60** | 5.1 Myr | BJ22: 0.76 pc |

## Past passes

| # | star | now at | astrometry (RUWE) | RV (km/s), source | straight line | potential | all known effects | when | published |
|---|---|---|---|---|---|---|---|---|---|
| 1 | **Scholz's Star** | 6.3 pc | DR4 (35) | +83.1 ± 0.4, Burgasser et al. 2015 | 1.38 | 1.38 | **1.38 ± 0.03** | 75 kyr ago | Mamajek et al. 2015: ~0.25 pc, ~70 kyr ago |
| 2 | Gaia DR4 3054509410098672000 | 40 pc | DR4 (2.0) | +70.3 ± 0.3, Gaia DR3 | 2.00 | 2.00 | **2.00 ± 0.02** | 562 kyr ago | BJ22: 0.616 pc (ours 0.61): agrees |
| 3 | **HD 7977** | 76 pc | DR4 (2.4) | +26.4 ± 0.3, Gaia DR2; DR3 +26.8 | 1.56 | 2.11 | **2.22 ± 0.14** | 2.83 Myr ago | BJ22 (DR3): < 0.05 pc; BJ18 (DR2): 0.43 pc |
| 4 | HD 168769 | 57 pc | EDR3 | +26.4, Gaia DR2; Pulkovo +26.4 | 3.36 | 3.03 | **3.04 ± 0.09** | 2.13 Myr ago | BB21: 0.96 pc (ours 0.93): agrees |
| 5 | UCAC4 342-046196 | 64 pc | DR2 | +38.0 ± 0.9, Gaia DR2; DR3 +36.0 | 2.73 | 2.70 | **3.3 ± 2.0** | 1.66 Myr ago | none |
| 6 | SIPS J0425-6355 | 23 pc | DR4 (1.05) | +491.4 ± 1.2, SDSS DR17 | 3.51 | 3.51 | **3.50 ± 0.01** | 45 kyr ago | none |
| 7 | θ Col | 239 pc | DR4 (0.95) | +45.3 ± 1.8, Kharchenko et al. 2007 | 12.2 | 3.15 | **3.6 ± 1.3** | 5.0 Myr ago | (sky-color-history list) |
| 8 | Gaia DR4 3218956015577464064 | 191 pc | DR4 (0.95) | +58.4 ± 4.5, Gaia DR3 | 6.27 | 3.70 | **3.74 ± 0.43** | 3.2 Myr ago | BJ22: 0.85 pc |
| 9 | UCAC4 131-156178 | 147 pc | DR4 (5.7) | +99.0 ± 1.4, Gaia DR2 | 3.60 | 4.01 | **3.99 ± 0.15** | 1.45 Myr ago | none |
| 10 | Gaia DR2 4977165538926251776 | 36 pc | DR2 | +32.1 ± 0.7, Gaia DR2 | 4.05 | 3.94 | **4.0 ± 1.0** | 1.10 Myr ago | none |

BJ22: Bailer-Jones 2022 (DR3); BJ18: Bailer-Jones et al. 2018 (DR2); BB21: Bobylev & Bajkova 2021. Published distances are Galactic-potential medians in pc (1 pc = 3.26 ly).

## What this adds

- **Scholz's Star** passed 1.38 ± 0.03 ly (0.42 pc) from the Sun 75,000 years ago, using DR4's parallax and proper motion with Burgasser et al.'s radial velocity. That is farther than Mamajek et al.'s 0.25 pc, which used pre-Gaia astrometry. DR4 flags the solution as unreliable (RUWE 35, an unresolved M9.5+T5 binary with orbital motion), so the small quoted error is too optimistic. Its DR4 parallax is 157.5 ± 1.2 mas, against the 148.8 ± 1.1 mas SIMBAD adopts (2018AJ....155..265H).
- **HD 7977** has been called the closest known past encounter: under 0.05 pc 2.8 Myr ago in BJ22, using Gaia DR3. With DR4 astrometry it is 2.2 ± 0.1 ly (0.68 pc). The pass distance depends almost entirely on its tiny proper motion, and DR4 has it at (−0.42, −0.21) mas/yr against DR3's (+0.14, +0.01). With RUWE 2.4 it is likely an astrometric binary, so neither epoch's proper motion need be the systemic one. It is not in Hipparcos, so the Hipparcos–Gaia long-baseline proper motion is not available.
- **UCAC4 574-064555** would be the closest future pass in this project, at 0.59 ± 0.16 ly in 1.16 Myr. But its DR4 RUWE is 19, and BJ22 had flagged it as dubious.
- **New candidates** in no catalog: UCAC4 633-076473, UPM J1358+2752, UCAC4 342-046196, SIPS J0425-6355, UCAC4 131-156178 and Gaia DR2 4977165538926251776. Most have binary-like RUWE or DR2-only astrometry. SIPS J0425-6355's 491 km/s RV comes from a single survey.
- **Agreement:** for stars with clean DR4 astrometry and short trips, the literature-RV results agree with published values (3054…, HD 168769). Long trips show the same model sensitivity as in the 300 pc survey, in both directions: 2184… and 3218… come out *farther* than in BJ22.

## RV cross-check (VizieR)

For the stars with nominal passes under 1 pc, most literature RVs are confirmed by a second catalog (`lit_vizier.txt`). For example, UCAC4 574-064555 is −72.0 in Gaia DR2 and −71.7 in DR3, and HD 7977 is +26.45 in DR2 and +26.76 in DR3. Scholz's Star, θ Col and GES J0919−0759 have no RV in those catalogs and rest on a single source.

## Caveats

- **Astrometry for binaries.** Most of the closest passes here are stars that the DR4 survey excluded for their RUWE, i.e. likely binaries. Their proper motions may include orbital motion, and their errors are underestimated. Treat their ranges as lower limits.
- **The RV list is SIMBAD's.** Stars with an RV that SIMBAD hasn't adopted (e.g. in a catalog it doesn't ingest) are missed. VizieR was used only to check, not to search.
- **Mixed astrometry.** DR2/EDR3/Hipparcos solutions have larger errors and older systematics than DR4, and the Monte Carlo treats them without correlations.
