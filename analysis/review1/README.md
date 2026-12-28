# Calculations for the first review

Made for the comments of the first Valency review. Run them with `AP_ROOT` set to a folder laid out as in `../replication/mkroot.py`, unless the script says otherwise.

| Script | Question | Result |
|---|---|---|
| `nulls.py` (uses `fast.py`) | calibrated p-values of the fourth test and of the prediction test, with 20,000 simulated sets | 3 and 0 sets reach the observed p |
| `control_noise.py`, `control_sets.py` | false-positive rate of the group tests with the real timing of control stars | see below |
| `exchange.py` | 2e7 random assignments of the 18 orbits of the first test | 42 reach the true statistic, p = 2.1e-6 |
| `clock_offsets.py` | offset of each QLP sector that is common to all stars, from the control stars | sectors 87-99: -9 +- 16 s on average |
| `companions_without_87_99.py` | decisions on the companions without sectors 87-99, or with 40 s added to them | HD 82917 and BD-21 2641 become undecided without them; no change with 40 s |
| `hd64369_drift.py` -> `hd64369_drift.txt` -> `hd64369_prior.py` | orbit of HD 64369 if the rotation period drifts | 18-27 yr (1 sigma), 16-35 yr (2 sigma) for a drift of 5e-7 per yr |

`nulls.py` keeps 400 realizations of the noise per star (300 for the prediction test) and combines them at random, so the sets are not fully independent.
As a second number, Lambda alone is as large as observed in 0.7% (fourth test) and 0.3% (prediction test) of 10^6 simulated sets. The tests do not use this number:
Lambda also grows with the noise of the single realization, which the comparison with random orbits takes out.

Two runs of `hd64369_drift.py` with a random walk did not converge at 12,000 d (chi2 404 and 264); `hd64369_prior.py` does not use them.

## Group tests with real control timing

Sets of `control_sets.py`, with controls of similar number of sectors and error; 2000 sets for the DR4 orbits.

| | 84 stars (second test) | 57 stars (fourth test) |
|---|---|---|
| rate of p <= 0.05, random orbits | 0.048 | 0.047 |
| rate of p <= 0.05, DR4 orbits | 0.37 | 0.016 |
| rate of p <= 0.05, signal added | 1.0 | 1.0 |
| observed excess of Lambda over the random median | 34.1 | 28.7 |
| sets that reach it, similar controls | 1 of 2000 | 0 of 2000 |
| sets that reach it, any controls | 17 of 2000 | 11 of 2000 |

None of 400 choices of random orbits gives a rate as high as the DR4 orbits of the second test. HD 132988 (3256 d) gives half of the mean excess of these sets.
Without it the rate is 0.17, and for the 68 stars with orbits below 2000 d it is 0.14. The real data give p = 0.0002 without HD 132988 and p = 0.0004 for those 68 stars
(`long_orbits.py`); their excess of 25.0 is not reached in 2000 sets. All sets share 101 control stars, so they are not independent.

## Calculations for the second review

| Script | Question | Result |
|---|---|---|
| `sign_uncertainty.py` | velocity test with uncertain signs from timing | 0.08 wrong signs expected; p = 0.0028, below 0.0041 in 97.5% of draws |
| `window_pairs.py`, `window_sets.py` | group tests with control timing in matched observing windows | see below |

`window_sets.py`, 2000 sets, DR4 orbits: rate of p <= 0.05 and number of sets that reach the observed excess (34.1 and 28.7).

| Choice of the control stars | epochs matched within 120 d (median; 84, 57 stars) | 84 stars (second test) | 57 stars (fourth test) |
|---|---|---|---|
| similar number of sectors and error, as above | 0.33, 0.25 | 0.34, 0 sets | 0.02, 0 sets |
| also similar time span and epochs | 0.80, 0.75 | 0.05, 0 sets | 0.14, 0 sets |
| own window of the star | 0.86, 0.83 | 0.04, 0 sets | 0.04, 0 sets |

With random orbits the rates are 0.04-0.06, and with the signal added they are 1. The first row repeats the table above with other random numbers (there 1 of 2000 for the
second test). The control stars of the last two rows have smaller errors than the stars with orbits, by a factor of about 1.7-1.8 in the median. One of the 57 stars has no control
that covers its window and keeps the choice of the second row.
