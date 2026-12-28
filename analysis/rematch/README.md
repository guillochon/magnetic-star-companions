# Match of the catalog to DR4 by position (2026-12-27, after the timing analysis)

The stars to time were chosen with the Gaia DR2 identifiers in `inputs/stars.csv`; those inputs are kept because the fixed tests used them.
This folder holds the later match: the source within 5 arcsec that is closest in brightness. `match.py` makes `match.csv`; `impact.py` compares the samples (`impact.txt`);
`orb.csv` and `acc.csv` are all DR4 two-body and acceleration rows of the matched stars.

| Quantity | Identifier match | Position match |
|---|---|---|
| Catalog stars matched, of 1232 | 1124 | 1229 |
| Stars with a two-body entry | 234 | 251 |
| Stars with an acceleration | 132 | 138 |
| Stars with either | 357 | 380 |
| Timed stars with an accepted orbit | 102 | 102 (the same) |
| Eligible stars of the first test | 18 | 18 (the same) |
| Controls (at least four sectors) | 101 | 103 (adds HD 47144, HD 109809) |
| Controls with errors below 100 s, constant | 33, 30 | 33, 30 (the same) |
| Non-single stars with errors below 100 s, constant | 38, 17 | 38, 17 (the same) |
| Controls with a quadratic fit, above 4 sigma | 73, 2 | 75, 2 |

- Of the 1124 old matches 1105 are the same, 18 were the wrong source, and one (J053901.26+540638.5) has no source within 5 arcsec. 106 stars are new. Three stars stay unmatched.
- For ten stars G and the catalog V differ by more than 0.7 mag. For HD 71034A two sources of nearly equal brightness lie within 3 arcsec, so its match is ambiguous. The rule selects the source 2.7 arcsec away, as the old identifier did; it has a DR4 acceleration. The source at the catalog position (0.07 arcsec) has no solution, so the 138 accelerations would be 137 with that choice.
- 23 stars gain a DR4 solution. One was timed: HD 157644, type OrbitalPoorlyConstrained, which the test plan excludes. The other 22 had no timing; nine of them have an orbit of an accepted type and period and were timed afterwards (`../new9`), seven with success, which brings the timed stars with an accepted orbit to 109.
- `impact.txt` lists curvature significance without scaling by the scatter; HD 180582 falls below 4 sigma with the scaling of `scripts/final3.py`, which the paper uses (`curv.csv`).
- With 103 controls the test of the 84 stars gives Lambda 59.5 (random median 25.7, 95th percentile 37.1), p = 0.0005, against 60.1, 26.0, 37.5 and 0.0005.
- The joint fit with 103 controls: mean |k| 1.11 (1.00-1.26), scatter 0.20 (0.04-0.40), f_near 0.91 (0.68-0.98) for 102 stars; 1.17 (0.96-1.46), 0.35 (0.06-0.86), 0.72 (0.37-0.97) for the 84. The paper keeps the values with 101 controls.
