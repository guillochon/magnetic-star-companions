# Prediction of TESS sectors 100-111

Written 2026-12-27, before any flux of these sectors was looked at. Private dated file, not a public registration.
Known now: all earlier results for the 166 stars, their orbits, and which sectors observed them. QLP files of sectors 100-104 had been downloaded and dropped because of their clocks; their timing was never computed.

## Data
72 of the 166 stars were observed in sectors 100-111 (179 star-sectors), and 14 control stars (36 star-sectors; median timing error below 100 s, no DR4 solution, RUWE < 1.2).
Source per star-sector: the SPOC two-minute light curve if there is one, otherwise aperture photometry from a 7x7 pixel TESScut cutout of the full-frame images. QLP is not used.
Times: spacecraft time (TIME - TIMECORR) plus the Earth light time of the star, as before.
Cutouts: background = median of the faintest half of the border pixels; aperture = pixels above 20% of the peak, connected to the target; only cadences with QUALITY = 0 and a background below its median + 10 MAD. 30 min bins.
Timing: timing.py unchanged, all sectors together, starting from the earlier period.

## Checks before any comparison with an orbit
1. For 12 star-sectors with both sources, the cutout and the SPOC timing must agree: median offset below 20 s and scatter consistent with the errors.
2. Controls: a linear ephemeris from the sectors before 100 must predict the late sectors within the errors and wander seen earlier; no common offset above 30 s.
If one fails, the cause is sought without using orbits, and the change is written here.

## Test
For every star with late sectors: the logarithm of the likelihood ratio (orbit against no orbit, as Lambda in ../population, noise fixed in controls.json) with all sectors, minus the same with the sectors before 100.
This is the gain from predicting the late sectors: the earlier sectors set the ephemeris and the sign of k. The statistic is the sum over stars. It is compared with 5000 sets of random phasings.
The criterion is a calibrated p < 0.05: the fraction of at least 400 simulated sets without a signal (199 phasings each) with a raw p as small as the observed one.
Power is computed first, from epochs and errors. If it is below 0.5, a failure is called inconclusive.

## Also reported
The first test, the full-sample Lambda and the joint fit, all repeated with the late sectors; k of TYC 9244-433-1 and TYC 2660-164-1. No star is removed afterward.

## Outcome of the checks (2026-12-27, before any comparison with an orbit)
- 225 of 227 files were obtained; two cutouts had no usable data.
- Check 1 is not decisive. The median offset is 46 s, above the limit of 20 s, but the errors of these 12 pairs are 86 to 20000 s (scatter 0.63 of the errors). It was replaced by a direct test of the clock:
  the spacecraft times in the cutouts agree with the start times of the images to 1.5 s in the 10 sectors tried (clock_check.txt). The photometry was not changed.
- Check 2 passed: the late sectors of 14 controls differ from the earlier ephemerides by a median of -26 s, 0.5 of the errors (checks.txt). HD 61622 is late by 230 s (3 sigma).
- Usable for the test: 70 stars, 164 late sectors. Power 0.95 (38 of 40 sets); 0 of 40 sets without a signal pass (power.txt).
