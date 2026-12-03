# Gaia DR4 3619192060701871872: a future close pass by the Sun

An M dwarf (Teff ≈ 3500 K, G = 13.45) at 49.2 pc (160 ly). DR4 gives
ϖ = 20.316 ± 0.012 mas, μ = (0.175, −1.794) mas/yr and RV = −33.29 ± 0.64 km/s, so it is
heading almost straight at us. DR3 had the same astrometry but **no radial velocity**,
which is probably why it is not on the DR3-based encounter lists.

![Monte Carlo](encounter_montecarlo.png)

## Result (median, 16–84%)

| model | closest approach | when |
|---|---|---|
| straight line | 2.03 ± 0.04 ly (0.622 pc) | 1.445 ± 0.028 Myr |
| **Milky Way potential** | **2.33 ± 0.05 ly (0.714 pc)** | 1.442 ± 0.028 Myr |
| straight line, DR4 `tentative_parallax_bias` subtracted | 2.01 ly | 1.441 Myr |

All draws come closer than Proxima Centauri is today (4.24 ly).

The Galactic tide matters here: the star starts 39 pc above the Sun (b = +52°) and the
disc's vertical pull shifts its perihelion outward by 0.3 ly, more than 6σ of the
measurement error. The straight-line answer is therefore not the one to quote.

## Systematics (`sensitivity.py`, `sensitivity.json`)

- Disc density ±20% (local midplane density 0.08–0.12 Msun/pc³): ±0.056 ly. This is the
  largest single uncertainty, about the same size as the measurement error.
- The nearby molecular cloud complexes (Oph, Lupus, Taurus, Cha, CrA, Perseus, Aquila
  Rift, Orion) as generous point masses: +0.009 ly; with masses ×3, +0.027 ly. The star
  is high above the plane in the Local Bubble, and no cloud is within ~100 pc of its path.
- Individual stars along the path (`perturbers.py`, `perturbers.json`): among all 190,751
  DR4 stars within 100 pc that have an RV, the closest to the target's path passes at
  0.146 pc (30,000 AU), 40 km/s relative. Treated as an impulse and generously assumed
  to be 1 Msun, the biggest effect from any of them moves perihelion by 0.003 ly. The
  Sun's own pull on the star is of the same order. Stars without an RV (faint M dwarfs,
  brown dwarfs) aren't covered, but a 0.1 ly shift would need a pass within ~700 AU,
  which has a probability of about 2×10⁻⁴.
- Not modelled: unseen companion (RUWE 1.03 and a quiet RV, rv_renormalised_gof = −2.0,
  argue against a close one), RV zero-point (~0.1–0.3 km/s, smaller than the RV error),
  spiral arms or the bar (negligible over 50 pc and 1.4 Myr).

## Files

- `fetch.py`: DR4 `gaia_source` row from Gaia@AIP (token `GAIA_AIP` in `../.env`; uses the
  2h queue). Same access pattern as `cepheid-internet/src/stage0_build_targets.py`.
- `fetch_dr3.py`: DR3 counterpart via `gaiadr4.dr3_neighbourhood`.
- `simulate.py`: Monte Carlo. 200k draws from the full 6×6 DR4 astrometric covariance (incl.
  pseudocolour) plus Gaussian RV. Straight-line perihelion in closed form, and 20k draws
  leapfrogged with the Sun in a Miyamoto–Nagai disc + Plummer bulge + NFW halo potential
  (v_c = 250 km/s, ρ₀ = 0.10 Msun/pc³). Writes `samples.npz` and `results.json`.
- `plot.py`: `encounter_montecarlo.png`.
- `sensitivity.py`: disc-density and molecular-cloud tests.
- `neighbours.py`: DR4 stars within 3° and ±3 mas of parallax (no co-moving companion).
- `perturbers.py`: closest approach to the target of every DR4 star within 100 pc that has an RV.

Run from this folder with the cepheid-internet venv:
`../../cepheid-internet/.venv/Scripts/python.exe simulate.py && ... plot.py`
