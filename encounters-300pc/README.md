# Close stellar encounters with the Sun: Gaia DR4, stars within 300 pc

This extends `../encounters-100pc` out to 300 pc. It reuses that folder's scripts, and the integrator and star loader from `../gaia-dr4-3619192060701871872/simulate.py`.

![top 10](top10_encounters.png)

## Pipeline

1. **`fetch300.py`** runs a server-side prefilter on Gaia@AIP:
   - parallax > 3.333 mas;
   - a DR4 radial velocity;
   - the same quality cuts as the 100 pc survey: RUWE < 1.4, parallax/error > 10, expected RV S/N ≥ 10;
   - straight-line closest approach < 10 pc, within 20 Myr.

   It returns 3,401 stars and writes `prefilter_300pc.ecsv`, with all columns.
2. **`survey300.py`** drops stars with unreliable astrometry and white dwarfs (3,400 remain). It then:
   - integrates each star and the Sun through the Galactic potential, 20 Myr forward and 20 Myr back;
   - drops passes at the edge of that window;
   - keeps closest approaches under 3 pc (296 stars);
   - names the stars from SIMBAD.

   Writes `ranked.ecsv`.
3. **`../encounters-100pc/mc_top.py ../encounters-300pc`** runs the straight-line and Galactic-potential Monte Carlo for the 10 closest future passes.
4. **`../encounters-100pc/mc_effects.py ../encounters-300pc`** runs the "all known effects" Monte Carlo (5,000 draws) and the error budget (`effects_budget.md`).
5. **`../encounters-100pc/plot_top.py ../encounters-300pc 300`** draws the figure.
6. **Past passes.** The same three scripts with `--past` integrate backward and write `mc_past.json`, `mc_past.npz`, `effects_budget_past.md` and `top10_past_encounters.png`. `survey300.py` already traces every star 20 Myr into the past as well as the future.
7. **`sky_overlap.py`** redoes the bright stars from the sky-color-history encounter list with DR4 (`sky_overlap.json`).

## The three models

| model | what it includes |
|---|---|
| straight line | Gaia astrometry and RV with their full covariance, unaccelerated motion |
| Galactic potential | the same draws, with star and Sun integrated in a fixed disc + bulge + halo potential |
| all known effects | everything that can move the answer, each drawn independently in every Monte Carlo draw (list below) |

The "all known effects" model adds:
- Gaia errors inflated by ×1.2;
- Gaia zero-point systematics: parallax, proper-motion frame and RV;
- gravitational redshift;
- uncertainty in the potential parameters: disc mass ±10%, disc thickness ±15%, halo mass ±20%;
- ten nearby molecular-cloud complexes with uncertain masses, distances and motions;
- random encounters with unseen field stars, applied to both the star and the Sun;
- the Sun's own gravity.

See `../encounters-100pc/effects.py` for the details.

## Ten closest future passes (light years; median, ± half the 68% range)

| # | star | now at | straight line | Galactic potential | all known effects | when |
|---|---|---|---|---|---|---|
| 1 | Gliese 710 (HD 168442) | 19 pc | 0.17 | 0.175 | **0.171 ± 0.008** | 1.28 Myr |
| 2 | Gaia DR4 1132123559268892288 | 208 pc | 3.11 | 1.38 | **1.33 ± 0.47** | 2.6 Myr |
| 3 | LSPM J2146+3813 | 7 pc | 1.85 | 1.85 | **1.84 ± 0.01** | 82 kyr |
| 4 | LAMOST J045521.42+114441.2 | 108 pc | 1.89 | 1.89 | **1.81 ± 0.08** | 1.7 Myr |
| 5 | UCAC4 869-006293 | 170 pc | 7.13 | 2.03 | **1.91 ± 1.22** | 4.4 Myr |
| 6 | **Gaia DR4 3619192060701871872** | 49 pc | 2.03 | 2.33 | **2.29 ± 0.08** | 1.42 Myr |
| 7 | Gaia DR4 526024298511536640 | 120 pc | 13.8 | 2.67 | **2.98 ± 1.40** | 9 Myr |
| 8 | UCAC4 464-006057 | 31 pc | 2.84 | 2.74 | **2.69 ± 0.04** | 0.92 Myr |
| 9 | Gaia DR4 4480158353016525056 | 197 pc | 10.5 | 2.98 | **2.56 ± 0.73** | 5.1 Myr |
| 10 | Ross 248 | 3.2 pc | 2.99 | 2.99 | **2.97 ± 0.01** | 36 kyr |

The straight-line and Galactic-potential columns are for the nominal (published) Gaia values, from `ranked.ecsv`. The Monte Carlo medians of those two models are in `mc_top.json`.

Past passes are in their own section below.

### What changes going out to 300 pc

- **Five of the ten were not in the 100 pc list.** They are all 100–210 pc away now and take 2–9 Myr to arrive. Three are already published: 1132… (BJ22), LAMOST J0455+1144 (BJ22, BB22) and UCAC4 869-006293 (BJ18). Only 526… and 4480… appear in no catalog (see below).
- **The target drops from 3rd to 6th place**, but it is still the closest pass *found only in DR4*: it is the only top-10 star without a DR3 radial velocity.
- **The four longest trips are uncertain.** For 1132…, UCAC4 869, 526… and 4480…:
  - The Galactic tide changes the answer by several light years. Under straight-line motion they would miss by 3–14 ly.
  - Their uncertainty is dominated by what we don't know about the Galaxy, not by Gaia. In `effects_budget.md` the largest terms for these stars are the potential parameters and, for 526… and 4480…, the molecular clouds.
  - Their 95% ranges span roughly 0.3–5 ly. Treat them as candidates.
- The vertical tide alone shifts a star by about 4πGρ₀·|z|·t²/3. For 1132… (z ≈ 118 pc, t = 2.6 Myr) that is about 1.5 pc, and for UCAC4 869 about 3.5 pc. Shifts of this size are what the integration shows.

## Comparison with published catalogs

The comparison uses Bailer-Jones 2018 (DR2), Bailer-Jones 2022 (DR3), Bobylev & Bajkova 2020/2021/2022, and Fernandez-Puig et al. 2026. See `../encounters-100pc/catalog_check.md` for the stars within 100 pc.

| star | published | this work (Galactic potential) |
|---|---|---|
| LAMOST J0455+1144 (3295253979286613376) | BJ22: 0.559 pc at 1.69 Myr; BB22: 0.556–0.596 pc at 1.74 Myr | 0.579 pc at 1.71 Myr: **agrees** |
| 1132123559268892288 | BJ22: 0.90 pc (0.78–1.03) at 2.58 Myr, flagged as a known binary | 0.42 pc at 2.63 Myr: same time, **closer by 0.5 pc** |
| UCAC4 869-006293 (1722612190157591680) | BJ18 (DR2): 1.77 pc (1.43–2.17) at 4.48 Myr | 0.62 pc at 4.50 Myr: same time, **much closer** |
| 526024298511536640 | not in any catalog | 0.77 pc at 9.5 Myr |
| 4480158353016525056 | not in any catalog | 0.91 pc at 5.2 Myr |

Notes:
- All five stars had a DR3 RV as well as a DR4 one. They agree within errors, except 526…: DR3 gives −9.9 km/s and DR4 gives −12.3 km/s.
- 526… and 4480… are probably absent from BJ22 because:
  - their DR3 RV puts them past BJ22's 1 pc cut;
  - or they were filtered out as too long-range; at 9.5 Myr, 526… is at the edge of what anyone integrates.
- **Open discrepancy.** For 1132… and UCAC4 869, the published integrations give distances close to *our straight-line* numbers. Our integration pulls them much closer.
  - Our integrator reproduces straight-line motion with gravity off, and converges in time step.
  - It agrees with BJ22 to about 0.02 pc for the short trips, where the potential barely matters.
  - The tide estimate above says pulls of this size are physical.
  - The difference in the Sun's and the star's height above the plane is the likely cause. It depends on the adopted solar z (astropy default 20.8 pc) and on how the vertical tide is modelled.

  Until that is resolved, treat these two distances as model dependent. The "all known effects" spread (±0.5 and ±1.2 ly) only partly covers it.

## Past passes

![top 10 past](top10_past_encounters.png)

The same 3,400 stars, integrated backward 20 Myr with the Sun. 154 passed within 3 pc (142 will in the future). Ten closest (light years; median, ± half the 68% range; Monte Carlo medians in every column):

| # | star | now at | straight line | Galactic potential | all known effects | when |
|---|---|---|---|---|---|---|
| 1 | HD 32816 (A0 star) | 249 pc | 16.8 | 0.38 | **1.62 ± 1.36** | 5.2 Myr ago |
| 2 | UCAC4 237-008148 | 98 pc | 0.81 | 0.69 | **0.69 ± 0.02** | 1.17 Myr ago |
| 3 | Gaia DR4 2773250629157880192 | 74 pc | 12.8 | 1.30 | **2.55 ± 3.43** | 8.4 Myr ago |
| 4 | UCAC4 311-264091 | 127 pc | 3.66 | 1.29 | **1.27 ± 0.14** | 2.76 Myr ago |
| 5 | UCAC4 076-006432 | 65 pc | 2.09 | 2.08 | **2.08 ± 0.02** | 900 kyr ago |
| 6 | TYC 1662-1962-1 | 88 pc | 2.42 | 2.45 | **2.45 ± 0.04** | 1.53 Myr ago |
| 7 | BD-21 1529 | 113 pc | 2.73 | 2.68 | **2.65 ± 0.06** | 1.66 Myr ago |
| 8 | UCAC4 213-008644 | 25 pc | 2.72 | 2.73 | **2.73 ± 0.05** | 289 kyr ago |
| 9 | UPM J1121-5549 | 22 pc | 2.80 | 2.80 | **2.81 ± 0.02** | 284 kyr ago |
| 10 | UCAC2 21925028 | 166 pc | 3.58 | 2.93 | **2.91 ± 0.14** | 1.89 Myr ago |

The list is ranked by the Galactic-potential distance, as for the future passes.

- **The best-determined close pass** is UCAC4 237-008148: 0.69 ± 0.02 ly (0.21 pc), 1.17 Myr ago, the same in all three models.
- **HD 32816 and 2773… are tide-made.** In a straight line they miss by 13–17 ly; the integration brings them within about 1–2 ly. Their "all known effects" ranges are wide (95% up to 5–10 ly), driven by the potential parameters and, for 2773… (RV only 8.4 km/s), the gravitational-redshift correction and the measurement errors. Same caveat as the long future trips (see the open discrepancy above).
- **HD 32816 is an A0 star.** Gaia RVs of hot stars are less accurate than of FGK stars, and DR2 gave no RVs above 7,000 K, which is why the DR2 search could not have found it.

### Comparison with published catalogs

| star | published | this work (Galactic potential) |
|---|---|---|
| UCAC4 237-008148 (5571232118090082816) | BJ18: 0.232 pc (0.199–0.264) 1.16 Myr ago | 0.213 pc, 1.17 Myr ago: **agrees** |
| UCAC4 311-264091 (6608946489396474752) | BJ18: 0.491 pc (0.30–0.68) 2.76 Myr ago | 0.395 pc, 2.75 Myr ago: agrees within range |
| UCAC4 076-006432 (5261593808165974784) | BJ18: 0.636 pc 0.90 Myr ago | 0.638 pc: **agrees** |
| TYC 1662-1962-1 (1791617849154434688) | BJ18: 0.579 pc (0.50–0.65) 1.51 Myr ago | 0.752 pc, 1.53 Myr ago: farther |
| BD-21 1529 (2926732831673735168) | BJ18: 0.917 pc (0.82–1.01) 1.68 Myr ago | 0.823 pc: agrees within range |
| UCAC4 213-008644 (5553958176239495040) | BJ22: 0.890 pc (0.83–0.95) 309 kyr ago | 0.836 pc, 287 kyr ago: agrees within range |
| UPM J1121-5549 (5346007675222666752) | BJ22: 0.868 pc 285 kyr ago | 0.858 pc: **agrees** |
| UCAC2 21925028 (2924378502398307840) | BJ18: 0.880 pc (0.80–0.96) 1.84 Myr ago | 0.899 pc: **agrees** |
| HD 32816 (3228991219548947328) | not in any catalog | 0.12 pc, 5.2 Myr ago (very uncertain) |
| 2773250629157880192 | not in any catalog | 0.40 pc, 8.0 Myr ago (very uncertain) |

BJ18 ranges are 5–95%. Most of the BJ18 stars also appear in Bobylev & Bajkova 2020/2021. For short trips the agreement is as good as for the future passes; the two stars that no catalog lists are both long, tide-dominated trips.

### Overlap with the sky-color-history list

That project (Hipparcos/XHIP data, a simple flat-rotation-curve Galaxy) looked for stars that outshone Sirius at their closest approach, so its eleven stars are bright, mostly B stars, and mostly passed at several parsecs. Most are too bright for usable DR4 data: Canopus, Aldebaran, Adara and Ascella have no DR4 source; Mirzam, Algol and ρ Ori have no DR4 RV and poor astrometry (RUWE 1.4–5). Four can be redone (`sky_overlap.py`, 5,000 draws, Galactic potential):

| star | now at | DR4, Galactic potential | sky-color-history |
|---|---|---|---|
| ζ Lep | 22 pc | 1.27 pc (1.25–1.29), 0.82 Myr ago | 1.31 pc, 0.85 Myr ago |
| θ Col (DR4 astrometry, XHIP RV 45.3 ± 1.8 km/s) | 239 pc | 0.97 pc (0.79–1.17), 5.1 Myr ago | 2.21 pc, 4.73 Myr ago |
| ν Pup | 114 pc | 7.97 pc, 3.2 Myr ago | 8.66 pc, 3.56 Myr ago |
| ζ CMa (Furud) | 107 pc | 13.1 pc, 3.2 Myr ago | 14.0 pc, 3.27 Myr ago |

- **ζ Lep** is the one real overlap: it is in this survey's past list (21st, 4.1 ly) and agrees with both the sky project and Bailer-Jones 2015 (1.30 pc, 850 kyr ago).
- **θ Col** has no DR4 RV, so the survey cannot include it. Its straight-line miss is 3.75 pc; our potential pulls it to 0.97 pc, the sky project's simpler Galaxy to 2.2 pc. This is the same tide-model sensitivity as for HD 32816 and the long future trips.
- None of the survey's own top-10 past passes are in the sky list: they are faint M and K dwarfs, which never come near Sirius in brightness.

## Caveats

- **Completeness.** The survey only sees stars that are within 300 pc *now* and have a DR4 RV with S/N ≥ 10. Stars without one, or with binary-like astrometry, are covered with literature RVs in [`../encounters-lit-rv`](../encounters-lit-rv/README.md) (e.g. Scholz's Star, HD 7977). A star 300 pc away moving at 50 km/s takes about 6 Myr to arrive, so beyond about 5 Myr the list is increasingly incomplete. Faint M dwarfs at 200–300 pc mostly lack good RVs.
- **Binaries.** Orbital motion of an unresolved companion biases the measured velocity. The RUWE cut removes the worst cases, but not all. BJ22 flags 1132… as a known binary.
- **The Sun is not pulled by the listed stars themselves.** Each draw's Sun feels the Galaxy, the clouds and random field-star kicks, but not the specific stars in this table. The largest such effect is Gliese 710's pass at 1.28 Myr. It changes the Sun's velocity by about 2Gm/(bv) ≈ 7 m/s, which moves the Sun by about 0.03 ly by the time of the 1132… pass (2.6 Myr) and about 0.2 ly by the time of the 526… pass (9 Myr). Both are small against those stars' uncertainties. The star's own mass is also left out of the two-body focusing term, which is itself negligible.
- **Not modelled:** the bar and spiral arms (a time-dependent, non-axisymmetric Galaxy), stellar mass loss, and clouds beyond the ten largest nearby complexes.
