# Gaia ideas

Research ideas for **Gaia DR4** (released December 2026: 66 months of data, with epoch astrometry, photometry and spectra) that someone with an AI agent and public data could take on. Each idea was checked against the DR4 papers on arXiv and against SciX/ADS. The checks were keyword searches, so a project could still overlap work they missed.

The first row is a worked example: a project done in this repository.

## Summary

| # | idea | main data | novelty risk | status |
|---|---|---|---|---|
| 0 | [Close stellar encounters with the Sun](#0-close-stellar-encounters-with-the-sun-worked-example) | DR4 astrometry and RVs, SIMBAD RVs | covered topic, new data | **done:** [`close-encounters/`](close-encounters/) |
| 1 | [Dating changing-look AGN transitions](#1-dating-changing-look-agn-transitions) | DR4 AGN light curves, DESI/SDSS-V CL-AGN lists | low–medium | open |
| 2 | [AGN flares after black-hole mergers](#2-agn-flares-after-black-hole-mergers) | DR4 AGN light curves, LIGO/Virgo O1–O3 sky maps | medium | open |
| 3 | [Gaia as a pre-event archive for transients](#3-gaia-as-a-pre-event-archive-for-transients) | DR4 epoch photometry, Transient Name Server | low–medium | open |
| 4 | [Long-period binaries from DR4 plus later RVs](#4-long-period-binaries-from-dr4-plus-later-rvs) | DR4 epoch RVs and astrometry, LAMOST/APOGEE/DESI/SDSS-V RVs | medium–high | open, claim corrected |
| 5 | [Orbits of Cepheids and RR Lyrae](#5-orbits-of-cepheids-and-rr-lyrae) | DR4 Cepheid/RR Lyrae catalogs, binary tables, epoch RVs | medium | open |
| 6 | [Dippers among ordinary stars](#6-dippers-among-ordinary-stars) | DR4 epoch photometry and BP/RP spectra, ZTF, TESS | medium–high | open, prior ZTF work |
| 7 | [Systemic motions for binary encounter candidates](#7-systemic-motions-for-binary-encounter-candidates) | DR4 epoch astrometry, literature RVs | low | open, follows from row 0 |
| 8 | [Pulsation clocks for DR4 astrometric binaries](#8-pulsation-clocks-for-dr4-astrometric-binaries) | DR4 orbits, Kepler/TESS pulsation timing | low–medium | open |
| 9 | [Self-lensing pulses predicted from DR4 orbits](#9-self-lensing-pulses-predicted-from-dr4-orbits) | DR4 orbits with dark companions, TESS/ZTF light curves | medium | open |
| 10 | [Disappearing massive stars in Local Group galaxies](#10-disappearing-massive-stars-in-local-group-galaxies) | DR4 crowded-field photometry of M31, M33, LMC, SMC | medium–high | open |
| 11 | [Flare spectra from epoch BP/RP spectra](#11-flare-spectra-from-epoch-bprp-spectra) | DR4 flaring-star catalog, epoch BP/RP spectra | medium | open |

- Rows 1–6 come from a list another AI agent drew up after reading the Gaia papers on arXiv. They held up after fact-checking, some with corrections.
- Rows 7–11 are new ideas.
- Four ideas from the list did not hold up; see [Checked and left out](#checked-and-left-out).

---

## 0. Close stellar encounters with the Sun (worked example)

Which stars will pass, or have passed, within a few light years of the Sun?
- **Method:** every DR4 star with a radial velocity out to 600 pc, plus stars with literature RVs, integrated through a Galactic potential with a Monte Carlo over all known error sources.
- **What DR4 changed:**
  - **Gaia DR4 3619192060701871872**, a new DR4 RV, passes 2.3 ly from the Sun in 1.4 Myr.
  - **HD 7977**, published as the closest known past pass (< 0.05 pc, using DR3), moves out to 2.2 ly (0.68 pc), because its tiny proper motion changed between releases.
  - Several of the closest passes are likely binaries whose quoted errors are too small.
- **Prior work:** the topic is well covered; Bailer-Jones 2022 ([arXiv:2207.06258](https://arxiv.org/abs/2207.06258)) is the DR3 baseline. No DR4 encounter list had appeared by 5 December 2026. The DR4 paper on the nearest stars ([arXiv:2612.03619](https://arxiv.org/abs/2612.03619)) studies motions within 10 pc but not encounters.
- Everything is in [`close-encounters/`](close-encounters/).

![closest 20 future passes](close-encounters/encounters-combined/top20_encounters.png)

---

## Ideas that held up

### 1. Dating changing-look AGN transitions
Changing-look AGN gain or lose their broad emission lines. They are usually found by comparing two spectra taken years apart, which leaves the date of the transition open. Gaia's 2014–2020 light curves can pin down when the continuum changed.

- **Data:**
  - DR4's catalog of 1.97 million variable AGN (GLEAN2; [arXiv:2612.02681](https://arxiv.org/abs/2612.02681)) plus DR4 epoch photometry for the rest.
  - Changing-look samples from DESI ([2024ApJS..270...26G](https://scixplorer.org/abs/2024ApJS..270...26G/abstract) and its sequels) and SDSS-V ([2024ApJ...966...85Z](https://scixplorer.org/abs/2024ApJ...966...85Z/abstract)).
- **Fact check:** the GLEAN2 paper only builds the catalog, as claimed.
- **Prior work:**
  - Gaia Alerts have already been used to find changing-look quasars: 56 secure ones in Dennefeld et al. 2026 ([arXiv:2601.14932](https://arxiv.org/abs/2601.14932)).
  - The DESI and SDSS-V papers lean on ZTF, which starts in 2018.
- **What is new:** Gaia's uniform space photometry from 2014 to 2018, before ZTF existed, for a whole sample.

### 2. AGN flares after black-hole mergers
Mergers inside AGN disks may produce optical flares weeks to months later. Graham et al. searched ZTF for flares after the O3 mergers ([arXiv:2209.13004](https://arxiv.org/abs/2209.13004)). Veronesi et al. 2025 found no confident spatial correlation ([2025MNRAS.536.3112V](https://scixplorer.org/abs/2025MNRAS.536.3112V/abstract)).

- **Fact check:**
  - The ZTF reference is correct, and no Gaia-based search turned up.
  - DR4 ends in January 2020. It covers O1 and O2 (2015–2017, before ZTF) and O3a in full, but only the first two and a half months of O3b.
- **What is new:**
  - the first flare search after the O1 and O2 mergers;
  - southern-sky coverage for O3a.
- **Risk:** Gaia sees each source in short bursts of visits, typically weeks to months apart, so short flares can fall between them.

### 3. Gaia as a pre-event archive for transients
Cross-match transients from the Transient Name Server (novae, luminous red novae, supernova impostors, interacting supernovae, tidal disruption events) with DR4 sources. Then extract the 2014–2020 light curves of the progenitors and of the rise.

- **Fact check:** Gaia light curves have been used for individual objects, such as luminous blue variables ([2018MNRAS.473.4805K](https://scixplorer.org/abs/2018MNRAS.473.4805K/abstract)) and luminous red nova progenitor searches ([2022MNRAS.517.1884A](https://scixplorer.org/abs/2022MNRAS.517.1884A/abstract)). No systematic pre-event cross-match turned up.
- **Limits:**
  - Gaia reaches G ≈ 21, so only bright precursors are visible: Galactic transients, and impostor-like outbursts at tens of Mpc.
  - Transients after 2020 get a light curve from years before, not of the rise itself.

### 4. Long-period binaries from DR4 plus later RVs
- **The approach:** orbits longer than DR4's 66-month baseline are poorly constrained by Gaia alone. Fit DR4 epoch astrometry and RVs jointly with later epochs from LAMOST, APOGEE, DESI or SDSS-V, giving baselines of 12 years or more. This includes dormant black-hole and neutron-star candidates.
- **Correction:** the original list said only one object had been done this way (Gaia BH27; [arXiv:2612.05617](https://arxiv.org/abs/2612.05617)). That is wrong.
  - Within the first days of DR4, LB-1 ([arXiv:2612.04724](https://arxiv.org/abs/2612.04724)) and AS 386 ([arXiv:2612.04725](https://arxiv.org/abs/2612.04725)) were refit from DR4 epoch astrometry plus published RVs.
  - The Gaia team's dormant black-hole list ([arXiv:2612.04279](https://arxiv.org/abs/2612.04279)) and a method for partial orbits ([arXiv:2612.02630](https://arxiv.org/abs/2612.02630)) cover nearby ground.
  - Fitting tools are already out: harv ([arXiv:2611.35085](https://arxiv.org/abs/2611.35085)) and orbitize! v4 ([arXiv:2611.31357](https://arxiv.org/abs/2611.31357)).
- **What is still open:** a systematic, population-level analysis using the survey RVs.
- **Risk:** this is a crowded field moving fast.

### 5. Orbits of Cepheids and RR Lyrae
Fit companion orbits to the DR4 Cepheids and RR Lyrae using DR4 epoch astrometry and RVs, then compare the companions' masses with pulsation masses.

- **Fact check:** the DR4 Cepheid paper ([arXiv:2612.03559](https://arxiv.org/abs/2612.03559)) builds the catalog and does not fit orbits, as claimed.
- **Prior work:**
  - Spectroscopic binary Cepheids: VELOCE ([2024A&A...690A.284S](https://scixplorer.org/abs/2024A%26A...690A..284S/abstract)).
  - Interferometric masses for a few systems ([2025A&A...693A.111G](https://scixplorer.org/abs/2025A%26A...693A.111G/abstract), [2025ApJ...986...96E](https://scixplorer.org/abs/2025ApJ...986...96E/abstract)).
  - A forecast of which RR Lyrae binaries DR3 and DR4 can detect ([2026A&A...712A.223I](https://scixplorer.org/abs/2026A%26A...712A.223I/abstract)).
- **Caveats:**
  - A single-lined astrometric plus RV orbit gives the inclination and mass function, not both masses. A dynamical mass also needs the companion's mass, for example from UV spectra.
  - RR Lyrae in binaries are rare, so most of the yield will be Cepheids.

### 6. Dippers among ordinary stars
Search main-sequence stars for aperiodic, color-dependent dimming like Boyajian's Star, then confirm candidates with ZTF and TESS.

- **Fact check:** the DR4 young-star paper ([arXiv:2612.03491](https://arxiv.org/abs/2612.03491)) covers young stellar objects only, as claimed.
- **Correction:** the idea is not untouched. Tzanidakis et al. 2025 ([2025ApJ...991..118T](https://scixplorer.org/abs/2025ApJ...991..118T/abstract)) searched 63 million FGK main-sequence stars in ZTF and found 81 candidates.
- **What Gaia adds:**
  - the southern sky;
  - 2014–2018;
  - an epoch BP/RP spectrum taken during a dip, which measures how the dimming depends on wavelength and hence the dust grain size.

---

## New ideas

### 7. Systemic motions for binary encounter candidates
Several of the closest passes found in row 0 are likely unresolved binaries:
- **UCAC4 574-064555** (RUWE 19): its pass widens from 0.59 ± 0.16 ly to 3.9 ± 4.9 ly once its errors are scaled by its RUWE.
- **HD 7977** (RUWE 2.4): its proper motion changed between DR3 and DR4.
- **Scholz's Star** (RUWE 35).

The orbital wobble contaminates the proper motion, and the pass distance depends on the proper motion.

- **The approach:** fit an orbit or an acceleration model to each star's DR4 epoch astrometry, with literature RVs where they exist. That recovers the motion of the system's center of mass, which then gives a clean encounter.
- **Prior work:**
  - Encounter catalogs flag binaries but do not correct them (Bailer-Jones 2022). The DR3 analysis of HD 7977 and UCAC4 237-008148 ([2022RNAAS...6..152D](https://scixplorer.org/abs/2022RNAAS...6..152D/abstract)) uses catalog motions.
  - The LB-1 and AS 386 refits show that epoch-astrometry fits work.
- **Checks:** some of these stars may already have DR4 orbital solutions; check the DR4 non-single-star tables first. Orbits near the 66-month baseline will stay degenerate.

### 8. Pulsation clocks for DR4 astrometric binaries
This is the Gaia BH27 timing trick, applied to a population.

- **The measurement:**
  - A pulsating star in a binary arrives early or late as it moves around its orbit. This light-travel time measures the orbit's size in physical units (a₁ sin i, in light-seconds).
  - DR4's astrometric orbit gives the same orbit as an angle (a₀, in mas) plus the inclination.
  - Together they give the distance directly, independent of the parallax.
- **The sample:**
  - Murphy et al. 2018 ([2018MNRAS.474.4322M](https://scixplorer.org/abs/2018MNRAS.474.4322M/abstract)) found 341 binaries from pulsation timing of δ Scuti stars in Kepler, with periods of 100–1500 d. That is Gaia's best range for astrometric orbits.
  - TESS adds more pulsating A/F stars, hot subdwarfs and pulsating white dwarfs.
- **Uses:**
  - an independent check of DR4's orbital solutions and of the parallax zero point for bright stars;
  - both masses for systems where the companion is faint.
- **Prior work:**
  - No systematic comparison turned up.
  - BH27 is one object.
  - Nagarajan et al. 2026 ([2026PASP..138d4201N](https://scixplorer.org/abs/2026PASP..138d4201N/abstract)) used Gaia and Hipparcos to refute one timing-based orbit (BE Lyn).
- **Caveat:** the photocenter tracks the pulsator only when the companion is much fainter.

### 9. Self-lensing pulses predicted from DR4 orbits
- **The effect:** a white dwarf, neutron star or black hole passing in front of its companion magnifies it briefly.
  - For a 0.6 M☉ white dwarf 1 au from an M dwarf, the pulse is about 2% and lasts about 4 hours.
  - Around a Sun-like star it is about 0.2% for about 10 hours.
- **The approach:**
  - Kepler found a handful of these, and a blind TESS search found few ([2024PASP..136l4202Y](https://scixplorer.org/abs/2024PASP..136l4202Y/abstract)).
  - DR4 orbits with dark companions give the inclination and the time of conjunction. Select edge-on systems, predict when each pulse should happen, and look for it in TESS, ZTF and Gaia photometry.
  - A detected pulse measures the companion's mass and confirms that it is compact.
- **Prior work:** no search based on astrometric orbits turned up.
- **Risk:** only 0.1–0.5% of orbits at 1 au line up well enough, and the inclination errors must be about that small. The yield depends on how many dark-companion orbits DR4 has, probably thousands.

### 10. Disappearing massive stars in Local Group galaxies
A failed supernova is a massive star that collapses to a black hole without exploding. It would simply vanish.

- **Known cases:**
  - The best case so far, M31-2014-DS1, brightened in the mid-infrared in 2014 and faded optically by more than 10⁴ from 2017 to 2022 ([2026Sci...391..689D](https://scixplorer.org/abs/2026Sci...391..689D/abstract)). It was found in NEOWISE data.
  - The LBT survey of nearby galaxies found N6946-BH1.
- **The approach:**
  - DR4 includes crowded-field photometry of M31, M33 and the Magellanic Clouds. Their red supergiants are G ≈ 11–14 in the Magellanic Clouds and 16–20 in M31 and M33.
  - Search their 2014–2020 light curves for stars that fade by large factors or disappear.
  - The first test is whether DR4 recovers the start of M31-2014-DS1's fade.
- **Prior work:** no systematic Gaia search turned up.
- **Risk:** these galaxies together have a few core-collapse events per century, so fewer than one failed supernova is expected in DR4's 5.5 years. A null result is likely, but it still constrains the failed-supernova fraction. Fading caused by dust and luminous blue variable eruptions are by-products.

### 11. Flare spectra from epoch BP/RP spectra
Gaia records BP and RP spectra in the same transit as the photometry, so a flare caught during a transit comes with a low-resolution spectrum.

- **The approach:**
  - DR4's activity catalog lists 89,355 flaring stars ([arXiv:2612.02744](https://arxiv.org/abs/2612.02744)), and DR4 is the first release with epoch BP/RP spectra.
  - Fit the flare's continuum temperature and Balmer emission statistically, across spectral types.
- **Why it matters:** flare temperatures set the UV dose on planets around M dwarfs, and models often assume about 9,000 K.
- **Prior work:** flare catalogs from TESS, ZTF and ground surveys have one or two bands. No study of Gaia BP/RP flare spectra turned up.
- **Checks:** confirm that epoch BP/RP spectra are published for these sources, and that the blue end has enough signal for red dwarfs.

---

## Checked and left out

| idea from the list | why it was dropped |
|---|---|
| Counterparts to unidentified gamma-ray sources (spider pulsars) via orbital modulation and astrometric wobble | <ul><li>Spider orbits last hours, so the astrometric wobble is a few µas at most, far below Gaia's precision.</li><li>Systematic photometric searches already exist with ZTF ([2025ApJ...978..106L](https://scixplorer.org/abs/2025ApJ...978..106L/abstract)), COBIPULSE ([2024ApJ...977...65T](https://scixplorer.org/abs/2024ApJ...977...65T/abstract)) and TESS.</li><li>The claimed 2027 ESA paper on ellipsoidal modulation could not be verified.</li></ul> |
| Runaway stars from supernovae, cleaned of binaries | <ul><li>El-Badry et al. 2026 ([arXiv:2606.11293](https://arxiv.org/abs/2606.11293)) already ran a systematic, fully classified survey for hypervelocity supernova survivors.</li><li>Updating it with DR4 is the obvious next step for that group.</li><li>The cited DR3 paper (Igoshev et al., [arXiv:2209.09915](https://arxiv.org/abs/2209.09915)) is correct but no longer the frontier.</li></ul> |
| Tidal circularization versus age | Bashi et al. 2023 ([2023MNRAS.522.1184B](https://scixplorer.org/abs/2023MNRAS.522.1184B/abstract)) did this with Gaia DR3 orbits. They found the cutoff period depends on temperature, not age. |
| All-sky Hα variability from epoch BP/RP spectra | <ul><li>Already covered, all-sky, by the DR4 emission-line star paper ([arXiv:2612.06096](https://arxiv.org/abs/2612.06096)): ~37,000 sources from BP/RP spectra, ~12,000 from RVS spectra.</li><li>The symbiotic-star paper uses synthetic Hα photometry ([arXiv:2612.03528](https://arxiv.org/abs/2612.03528)).</li><li>The "89 sources" in the original list were only the cluster paper's subset ([arXiv:2612.03738](https://arxiv.org/abs/2612.03738)).</li></ul> |

**Topics the list warned off:** convective jitter in red supergiants, varstrometry for dual AGN, and astrometric microlensing predictions. These are well covered, and the DR4 microlensing papers ([arXiv:2612.04044](https://arxiv.org/abs/2612.04044), [arXiv:2612.06217](https://arxiv.org/abs/2612.06217)) add to that. The list also named close encounters with the Sun. That topic is covered for DR3 but had no DR4 paper yet, which is why it worked as the example in row 0.

## How the checks were done

- **Papers searched:**
  - all arXiv postings mentioning Gaia DR4 from 20 November to 3 December 2026: 83 papers, 50 of them DR4 release papers;
  - SciX keyword searches for each idea.
- **The cited papers:** all eight links in the original list point to the papers they describe.
- **Limits:**
  - The searches were keyword-based and done in one pass.
  - Papers from the Gaia team still to come, and work in progress elsewhere, are not visible.
