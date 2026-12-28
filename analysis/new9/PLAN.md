# Third test: the nine stars that the first Gaia match missed

Written 2026-12-27, before any light curve of these stars was downloaded. Private dated file, not a public registration.

STARS. HD 152099, J223811.04+533238.4, J052621.99+491939.9, J051540.30+370025.0, HD 58151, J004555.55+553553.8, HD 136575, J034550.78+592754.7, J081342.91-053547.1:
every star of the catalog that the match by position (../rematch) gives an orbit of an accepted type (AstroSpectroSB1, Orbital, SB1, SB2) and period (15-3500 d), and that was never timed. All nine are of type Orbital.
KNOWN NOW: their DR4 orbits and catalog periods. Nothing about their timing. The results for the other 102 stars are known.

TIMING. The scripts ingest.py, patch.py and timing.py, unchanged, with the same quality cuts. Two stars that were timed before (HD 248784, HD 213871) go through the same run; their timing must
agree with the stored values (median difference below 1 s), otherwise the run is not used. A star with fewer than four sectors or no coherent signal is listed as not timed, as before.

TEST (one). The statistic of ../population (Lambda, k = 1 +- 0.1 against no delay, orbit errors averaged, both signs), with the noise parameters already fixed in ../population/controls.json,
summed over all of the nine stars that yield at least three sector values. p = fraction of 10000 sets with random periastron time and angle that have Lambda at least as large. Passed if p < 0.05.
The power is computed first, from the epochs and errors alone with simulated times. If it is below 0.5, a failure is called inconclusive and a pass is still reported with the power.

REPORTED IN EVERY CASE, whatever the outcome: the test, the power, which stars were not timed, the test without each star in turn, and the phase test of the first analysis for stars that meet its eligibility rule
(at least six sectors, expected error on k at most 0.5). The first test stays as it was, with 18 stars; new eligible stars are listed separately.
The joint fit of ../population is repeated with the new stars, the same model and priors, and its new values replace the old ones in the paper.
No star is removed after the timing is seen.
