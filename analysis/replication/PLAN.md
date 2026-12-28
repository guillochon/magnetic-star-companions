# Replication of the first test on new stars

Written 2026-12-27, before any light curve of these stars was downloaded. Private dated file, not a public registration.
Reason: the second test was designed after the first result was known, and the third had a power of 10%. This one repeats the FIRST test, with its rules, on stars that are not in the sample of the paper.

## Known now
All results for the 109 stars of the paper. For the new stars: their DR4 orbits (they were part of the census in ../census), brightness, type and the number of TESS sectors. Nothing about their light curves.
The period finder (period.py) was developed on the stars of the paper only. With its periods instead of the published ones the first test gives p = 3.3e-7 (20 eligible stars, among them all of the 18).

## Stars
Magnetic types (Si, Sr, Cr, Eu) of Renson & Manfroid (2009) and Huemmerich et al. (2020), selected from spectra as in ../census/CONFIRM.md, with a DR4 orbit of type AstroSpectroSB1, Orbital, SB1 or SB2 and 15-3500 d (227 stars),
a TIC entry and at least four usable TESS sectors (131 stars; 61 have at least six; sample.csv). None is among the 1232 catalog stars of the paper.
Rotation period from period.py: 0.4-8 d. Semi-amplitude of the light curve at least 5 mmag, as for the first sample.

## Timing
ingest.py, patch.py and timing.py unchanged, except that the period search in timing.py covers +-0.12% instead of +-0.03%, because the periods are measured, not published. On the stars of the paper this changes nothing.

## Primary test (one)
The first test, unchanged (../scripts/blind.py): eligible stars have at least six sectors and an expected error on k of at most 0.5; each gets a p-value from 20000 random phasings; velocities fix the sign of k; Fisher's method combines them.
Passed if the combined p < 0.05.

## Power, before the comparison
From the epochs and errors of the eligible stars, with simulated times: k = 1 +- 0.1, noise and wander from ../population/controls.json. If the power is below 0.8, the amplitude limit is lowered once, to 2 mmag, before any comparison with the orbits.
If it is still below 0.5, a failure is called inconclusive.

## Secondary, reported in every case
1. Eligible stars whose orbit has velocities (type not Orbital): the number with k > 0 when the sign is left free. Chance is 1/2 each.
2. The statistic Lambda of ../population for all other timed new stars, noise fixed as in controls.json, 5000 random sets.
3. The first test's combined p for all eligible stars, old and new, and the joint fit of ../population with all stars. Its values replace those in the paper.
4. The primary test without each star in turn, and the median |k|.

No star is removed after the comparison with the orbits. The result goes into the paper whatever it is.

## Amendment 1 (2026-12-27, AFTER the timing, BEFORE any comparison of the timing with an orbit)
Seen so far: periods, amplitudes, numbers of sectors, timing errors, and the simulated power. Not computed: any k, any p-value or any Lambda of the real data.
- With the 5 mmag limit one star is eligible (power 0.40), so the limit was lowered to 2 mmag as planned: two eligible stars of 57 timed, power 0.53. The six-sector rule removes most of these stars, although many have precise timing.
- The main test is therefore Lambda of ../population summed over ALL 57 stars, with the noise fixed in controls.json. Its power is 0.90. The primary test above is still reported, with its two stars; it cannot decide the question alone.
- Without a signal 8% of 160 simulated sets give p < 0.05, so the p-value from random phasings is slightly too small. The main test is judged by a calibrated p-value:
  the fraction of at least 400 simulated sets without a signal whose p-value is as small as the observed one (observed: 5000 random sets; simulated: 199 each).
  Passed if the calibrated p < 0.05.
- The same calibration is computed for the second test of the paper (84 stars) and reported.
- Secondary 2 (Lambda without the eligible stars) is replaced by the main test. Also reported: the main test without the five stars that favor their orbits most.
