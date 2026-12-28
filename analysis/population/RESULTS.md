# Population fit: results (2026-12-27)

All numbers are derived here from the files in this folder. Intervals are 95%. Plan and its two amendments, both made after seeing results: PLAN.md.

## Test of the 84 unused stars (fixed in advance): passed
Lambda = 60.1 for the DR4 orbits; random periastron times and angles give a median of 26.0 and a 95th percentile of 37.5.
None of 2000 random sets reaches the real value: p = 0.0005, the smallest value possible with 2000 sets (test.log).
- False alarms: 1 of 60 simulated data sets without a signal has p < 0.05, 9 of 60 have p < 0.1.
- Power: 16 of 16 simulated data sets with a signal in every star pass.
- Repeats made after the result (test2.log): without the three stars with a lost rotation count p = 0.001; also without the five stars that favor the orbits most p = 0.001 (none of 1000 sets in both).
- The control-star fit that fixed the noise has s_r at its upper limit (controls.json). The p-value rests on the random orbits, not on that noise model being right.
- 84 stars is the number tested, not the number detected one by one: a single star changes Lambda by at most 5.9.

## Fit of all 102 stars (amended model)
| Data | mu (mean k) | tau (scatter of k) | phi | f_near |
|---|---|---|---|---|
| all | 1.11 (1.01-1.26) | 0.20 (0.04-0.39) | 0.98 (0.89-1.00) | 0.91 (0.68-0.98) |
| without HD 63204, HD 210071 (post hoc) | 1.07 (0.99-1.20) | 0.12 (0.03-0.30) | 0.97 (0.87-1.00) | 0.94 (0.78-0.98) |
| 84 unused stars | 1.18 (0.97-1.46) | 0.34 (0.07-0.78) | 0.95 (0.78-1.00) | 0.72 (0.39-0.96) |
| 18 tested stars | 1.10 (0.97-1.30) | 0.19 (0.04-0.42) | 0.96 (0.85-1.00) | 0.90 (0.63-0.99) |
| orbits swapped between stars, 3 sets | 0.38, 0.76, 0.35 | 0.64, 0.79, 0.69 | 0.74, 0.68, 0.84 | 0.24, 0.27, 0.28 |

f_near is the fraction of all stars with a delay within 50% of the prediction. The rotation count is lost in 2% (1-4%) of the stars.
Leaving out the controls or using white-noise wander changes mu by at most 0.02 and f_near by at most 0.01.

The paper now uses the fit with seven more stars (`../new9/RESULTS.md`); the values above are for the first 102.

## Limits
- phi must not be quoted as evidence. It stays high with swapped orbits, because a broad range of k counts as "following". The plan expected it to be small there; that check failed.
- f_near was defined after seeing this. It separates real from swapped orbits for all stars. For the 84 stars alone its interval overlaps the swapped ones, so their evidence is the test above.
- The k values of the 18 tested stars were known before the fit, so the fit is not blind.
- The first model failed (common error factor at its limit) because of three stars with a lost count: HD 201834, J203252.92+440742.5, J042410.70+540958.6. Its output is kept in fit_v1.*.
- 24 simulated data sets: mu has no bias and scatters by 0.09; phi comes out 0.04 too high, tau 0.04 too high. The truth lies inside the 95% intervals in 24, 24 and 23 of 24. f_near was not calibrated on simulations.
- The two chains of each fit differ by up to 0.26 standard deviations in the mean, so the last digit is uncertain.
- The noise terms (wander, error factor) trade off against each other and depend on the model; do not quote them as measurements.
