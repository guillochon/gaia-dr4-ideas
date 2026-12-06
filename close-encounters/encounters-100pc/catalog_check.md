# Top 10 vs. published encounter catalogs

Checked against the full texts (arXiv LaTeX, via SciX) of:

- **BJ18**: Bailer-Jones et al. 2018, A&A 616, A37 (Gaia DR2) — https://scixplorer.org/abs/2018A%26A...616A..37B/abstract
- **BB20, BB21**: Bobylev & Bajkova 2020, AstL 46, 245; 2021, AstL 47, 180 (DR2 / EDR3 compilations)
- **BJ22**: Bailer-Jones 2022, ApJL 935, L9 (Gaia DR3, all perihelia < 1 pc) — https://scixplorer.org/abs/2022ApJ...935L...9B/abstract
- **BB22**: Bobylev & Bajkova 2022, AstL 48, 542 (Gaia DR3, < 1 pc)
- **FP26**: Fernandez-Puig et al. 2026, A&A (arXiv:2605.16496; DR3 + CARMENES RVs, 100 pc, straight-line motion)

A SciX full-text search turned up no encounter paper that uses DR4 yet. VizieR and SIMBAD at
CDS were unreachable, so the online-only parts of BJ18 (encounters out to several pc) could
not be checked.

| star | this work (DR4, potential) | published | status |
|---|---|---|---|
| Gliese 710 | 0.054 pc, 1.280 Myr | BJ22 0.064 [0.060, 0.068] pc, 1.292 Myr; BB22 0.051 pc; FP26 0.0621 pc, 1.345 Myr | known |
| LSPM J2146+3813 | 0.568 pc, 82 kyr | BJ22 0.568 pc, 83 kyr; BB22 0.569 pc; FP26 0.564 pc, 81.9 kyr; also BB21 | known |
| **Gaia DR4 3619192060701871872** | **0.714 pc, 1.443 Myr** | in none of them | **new: no RV in DR3** |
| UCAC4 464-006057 | 0.841 pc, 933 kyr | BJ22 0.862 pc, 929 kyr; BJ18 0.824 pc, 909 kyr; BB22 0.862 pc; BB20, BB21 | known |
| Ross 248 | 0.915 pc, 36 kyr | BJ22 0.934 pc, 36 kyr; BB22 0.933 pc; FP26 0.919 pc | known |
| Proxima Cen | 0.979 pc, 26 kyr | FP26 0.968 pc, 26.6 kyr | known |
| MCC 869 | 1.048 pc, 91 kyr | none | no RV in DR3; just outside the 1 pc cut those lists use |
| UCAC4 470-061234 | 1.146 pc, 2.00 Myr | none | had a DR3 RV (−37.9 ± 0.7 km/s); beyond 1 pc |
| Barnard's star | 1.156 pc, 10 kyr | (well known, ~1.15 pc in ~10 kyr) | known |
| Gaia DR4 4312544849139966464 | 1.183 pc, 548 kyr | none | had a DR3 RV (−97.7 ± 4.5 km/s; DR4 −93.5 ± 2.3); beyond 1 pc |

Where they overlap, this pipeline matches BJ22 to within ~0.02 pc (a few %) and ~1% in time.
The Gliese 710 offset (0.054 vs 0.06 pc) comes from the DR4 vs DR3 astrometry and RV.

**Conclusion.** Gaia DR4 3619192060701871872 is the only star in the top 10 that crosses
inside 1 pc and isn't in any published list. It couldn't have been: DR3 had its astrometry but
no RV. Among DR4 stars within 100 pc that pass the quality cuts, it is the **third-closest
future pass**, after Gliese 710 and LSPM J2146+3813, and the closest **newly identified** one.
