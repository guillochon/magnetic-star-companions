# Later sectors, other photometry and velocities: results (2026-12-27)

Plan, checks and power: PLAN.md (committed before the flux was looked at, and before the comparison).

## Prediction of sectors 100-111 (70 stars, 164 late sectors): passed
Gain in Lambda 16.5; random orbits: median -1.0, 95th percentile 6.0. None of 5000 reaches it, raw p = 0.0002 (test.txt).
None of 400 simulated sets without a signal has so small a p: calibrated p < 0.0025. One set reached the resolution limit of 0.005 and gave 0.0026 with 5000 orbits (calfine.py, added after the test).
Raw p without the 1, 3 and 5 stars with the largest gain: 0.0002, 0.0014, 0.0122. The stars also took part in the earlier tests; only the data are new.

## First test repeated with the late sectors (after the prediction test)
26 eligible stars, p = 7.3e-11; the 6 newly eligible alone p = 0.0016; all 20 stars that were eligible before keep the sign of k (first_test.txt). HD 75293 has k = -12.6 with a poor fit.

## Joint fit of 166 stars with the late sectors (used in the paper)
Mean k 1.23 (1.09-1.39); 1.07 (0.99-1.17) without four stars chosen after the result. Almost unchanged (fit.txt).

## Velocities of the two new stars with |k| near 2 (velocities.txt, second_lines.txt)
- TYC 9244-433-1: DR4 epoch velocities give k_RV = 0.98 +- 0.10 (own measurement 0.92 +- 0.11), timing 2.26 +- 0.10, same sign. Blended light of two stars does this. No second set of lines was found (p = 0.74), but the lines are too broad for that search to be sensitive.
- TYC 2660-164-1: k_RV = -0.16 +- 0.15. No orbital motion is seen, so the timing is not confirmed. The two halves of the spectrum disagree (-0.75 +- 0.23, 0.29 +- 0.21).

## Gaia DR4 G photometry: not useful for timing
For all 158 stars with data the error per third of the mission exceeds half of the predicted delay (median error 1140 s for the whole mission, median delay 236 s). Eight stars could not be downloaded.
ASAS-SN, KELT, ZTF and Hipparcos were not tried.
