# Population fit of the rotation timing: plan

Written 2026-12-27, before the fit was run. Private dated file, not a public registration.

Known at this point: the results of the registered test for the 18 eligible stars (Table 1 of the paper).
The other 84 stars with an accepted orbit were not used there: 56 have fewer than six sectors, 28 an expected error on k above 0.5.
A table of single-star fits exists for the 28 (blind.csv); only summary medians of it were looked at.

## Data
The 102 timed stars with an accepted DR4 orbit and, for the behavior of the clock alone, the control stars
(no DR4 non-single solution, RUWE < 1.2, at least four sectors). One time per sector, as in the registered test. Stars with fewer than three sectors carry no information.

## Model of one star
O-C = a + b t + k h(t) + wander + noise.
- h(t): delay predicted by the DR4 orbit. Its errors are included by averaging the likelihood over 100 orbits drawn from the DR4 errors and correlations.
  (Order of the elements in the correlation vector, inferred from the correlations: a, omega, Omega, i, e, P, Tp. For orbits with velocities: independent errors, with correlation 0.99 between omega and Tp.)
- noise: the timing errors times one factor g for all stars.
- wander: a random walk of the phase, r seconds per square root of a year. A fraction f_w of the stars wanders, with log10 r normal (mean m_r, width s_r); the others have r = 0.
- a, b: free, flat prior.

## Population
- A fraction phi of the stars follows its DR4 orbit, with k drawn from a normal distribution (mean mu, width tau). The others have k = 0.
- For purely astrometric orbits the sign of k is unknown, so both signs have probability 1/2. Orbits with velocities have k > 0.
- Flat priors: phi, f_w in 0-1; mu in 0-2.5; tau in 0.02-1; g in 0.4-2; m_r in 0.7-3.2; s_r in 0.1-1.

## Test of the 84 unused stars (one test, nothing fitted to them)
g and the wander distribution are first fitted to the control stars alone. Then
Lambda = ln L(phi = 1, mu = 1, tau = 0.1) - ln L(phi = 0), summed over the 84 stars.
p-value: fraction of 2000 sets in which every star gets a random periastron time and angle that have Lambda at least as large.
Passed if p < 0.05. The power is estimated from simulations before the real value is computed.

## Fit of all stars
Posterior of phi, mu, tau, f_w, m_r, s_r, g from the 102 stars and the controls together. Headline numbers: phi and mu with 95% intervals.
Checks: simulated data sets with known values (is the truth inside the 68% and 95% intervals as often as it should be?), the fit without HD 63204 and HD 210071,
without the 18 stars, without the controls, with a white-noise wander instead of a random walk, and with the orbits swapped between stars (phi should then be small).

## Amendment 1 (2026-12-27, AFTER the test of the 84 stars and after a first fit)
The first fit drove the common error factor g to its upper limit (2.0), although the controls and the 18 tested stars ask for 0.55.
Three stars cause this (HD 201834, J203252.92+440742.5, J042410.70+540958.6): their times scatter by thousands of seconds, so the count of rotations is lost.
The model had no state for this. Changes, for all stars:
- A fraction f_lost of the stars has lost the count: scatter of 0.29 rotation periods (a uniform phase), no information on k. phi now refers to the other stars.
- The error factor differs between stars: log-normal with center g0 (0.2-3) and width s_g (0.05-1 in natural log), on a grid from 0.3 to 4.
The first fit is kept in fit_v1.json. The test of the 84 stars is not changed; it is repeated without the three stars as a check.

## Amendment 2 (2026-12-27, AFTER the second fit)
With swapped orbits phi stays at 0.7-0.8, not small as the plan expected: a broad distribution of k around a small mean counts as "following".
phi alone is therefore not evidence. Added: f_near = (1 - f_lost) phi P(0.5 < k < 1.5), the fraction of all stars with a delay within 50% of the prediction,
computed for the real and the swapped orbits. This quantity was chosen after seeing the fits.
