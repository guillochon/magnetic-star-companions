# Replication on new stars: results (2026-12-27)

Plan and its amendment: PLAN.md (committed before the download, and before any comparison with an orbit). Numbers are derived here; intervals are 95%.

## Main test (Lambda, 57 stars): passed
Lambda = 31.9; random phasings: median 3.2, 95th percentile 11.6. None of 5000 reaches it, raw p = 0.0002 (test_main.txt).
Calibration: none of 400 simulated sets without a signal has so small a p, so the calibrated p < 0.0025. Among these sets 10% have raw p < 0.05, so the raw value is not used alone.
The simulated sets use 199 random phasings and cannot resolve p below 0.005. The three sets at that limit were repeated with 5000: p = 0.0026, 0.0112 and 0.009 (calfine.py, a step added after the test).
Power 0.90 (36 of 40 sets with a signal). Without the five stars that favor their orbits most, raw p = 0.0018. No star adds more than 6.3 to Lambda.

## Original primary test (first test, unchanged): passed, but with two stars only
Fisher p = 0.0027. TYC 9244-433-1 (Renson 35520) k = 2.25 +- 0.11, p = 0.006; TYC 2660-164-1 (Renson 51500) k = 2.03 +- 0.18, p = 0.049. Median |k| = 2.14. No eligible star has an orbit with velocities, so the sign test was not possible.
All 20 eligible stars, old and new: p = 2.9e-8.

## Calibration of the paper's second test (84 stars)
5% of 400 sets without a signal have p < 0.05 and none has p <= 0.01, so its p-value stands.

## Joint fit of 166 stars
| Data | mean k | scatter | f_near |
|---|---|---|---|
| all 166 | 1.23 (1.10-1.38) | 0.39 (0.25-0.55) | 0.68 (0.52-0.85) |
| without HD 63204, HD 210071 | 1.21 (1.06-1.36) | 0.36 (0.10-0.53) | 0.71 (0.53-0.94) |
| also without the two new stars above (after the result) | 1.08 (1.00-1.19) | 0.12 (0.03-0.28) | 0.93 (0.80-0.97) |
| 57 new stars | 1.45 (0.97-1.84) | 0.56 (0.30-0.95) | 0.39 (0.19-0.61) |
| exchanged orbits, 3 sets | 0.68, 0.28, 0.45 | 0.78, 0.53, 0.76 | 0.20, 0.18, 0.22 |

The earlier mean (1.11) rose because of two precise stars with |k| near 2. For primaries of 2-3 Msun, a companion that gives 23-38% as much light as the star would explain them (light.py). This is not confirmed by a spectrum.

## Limits
- The main test was chosen after the numbers of sectors, the errors and the power were known, but before any comparison with an orbit.
- The orbits were public and known to us. The test shows a group effect; most stars have four or five sectors and cannot be tested singly.
- cal.py uses a faster solver of Kepler's equation than popfit.py; they agree to 1e-15.
