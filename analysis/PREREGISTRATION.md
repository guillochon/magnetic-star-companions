# Test plan, fixed 2026-12-27 11:17 PST before any new timing was computed

Known at this point: first-pass timing of 229 stars (at most 2 sectors a year) and all-sector timing of 23 stars.
Those stars are "seen". Every other star is "holdout".

SAMPLE. Stars in Bernhard+2015, Huemmerich+2016, Bernhard+2020 and Labadie-Bartz+2023 with published period
0.4-8 d and semi-amplitude >= 5 mmag, with TESS data in >= 4 sectors, and a Gaia DR4 nss_two_body_orbit row of type
Orbital, AstroSpectroSB1, SB1 or SB2 with 15 d < Porb < 3500 d. Excluded types: OrbitalPoorlyConstrained,
OrbitalAlternative, eclipsing, ScanAngle. One row per star: AstroSpectroSB1 > Orbital > SB1 > SB2.
SB1/SB2 rows must have Porb differing by > 5% from Prot and 2 Prot.
TIMING. One value per sector: both half-sectors, both pipelines (QLP SAP, TESS-SPOC PDCSAP) averaged.
Template from the star itself, 4 harmonics. Errors: larger of formal error and the star's own median half-sector
disagreement / 2. Sector points with fitted amplitude outside 0.6-1.6 of the template, or > 5 MAD of the pipeline
difference, are dropped. No cut uses the orbit comparison.
ELIGIBILITY. Expected error on k (from predicted curve, epochs and errors only) <= 0.5, and >= 6 sector points.
STATISTIC. Fit O-C = a + b t + k*pred(t). p_i = fraction of 20000 random (Tp, omega) phasings with the same P and e that
fit at least as well. Astrometry-only orbits: sign of k free. Orbits with velocities: sign fixed, k > 0 required.
COMBINATION. Fisher over eligible stars. Report: all; all without HD 63728; seen; holdout; k values for every star.
DECISION. Continue only if holdout p < 0.05 AND all-without-HD-63728 p < 0.01. Any later change is labelled post hoc.
CLOCK. Time stamps of the two pipelines must agree to < 5 s on common cadences, and stars with no DR4 non-single
solution and RUWE < 1.2 must have a sector scatter explained by their errors in the majority of cases.

## Amendment 1 (2026-12-27 11:32:49 PST, before any new timing was computed or seen)
Data-quality cuts from time stamps only (no pulse timing or orbit used):
- QLP sectors 100-104 dropped: after removing the true Earth light time, stars disagree on the spacecraft clock by 13-630 s, so the barycentric correction in the files is wrong; no SPOC product exists yet to rebuild it.
- Sector 77: the spacecraft clock steps by 80.8 s at BTJD 3407.12. The QLP times, rebuilt with a straight line, are corrected with the measured step.
- Sectors 87-99 (QLP only): stars agree to <2.5 s; kept with the constant 1.94 s offset removed.
- Entries whose "sector" number is above 200 (multi-sector products) dropped.
