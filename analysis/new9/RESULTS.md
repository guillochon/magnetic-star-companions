# Third test: results (2026-12-27). INCONCLUSIVE

The rules (PLAN.md) were committed in ade0816, before the light curves were downloaded.

- Pipeline check: HD 248784 and HD 213871 reproduce their stored timing (median difference 0.00 and 0.05 s, at most 0.5 s).
- Seven of nine stars timed. Not timed: J223811.04+533238.4 (no usable light curve) and J034550.78+592754.7 (three sectors).
- Power, computed before the test: 10% of 60 simulated sets with a signal pass, against 7% without one (power.log). The stars have three to five sectors.
- Test: Lambda 0.59, random median 0.61, 95th percentile 1.41, p = 0.52. Not passed; inconclusive by the rule fixed in advance (power below 0.5). Without each star in turn p = 0.23-0.69 (test.log).
- No star is eligible for the first test (at least six sectors), so that test stays at 18 stars.
- J052621.99+491939.9 and J004555.55+553553.8 have residuals of thousands of seconds; the rotation count is probably lost. The latter has the most significant DR4 orbit of the nine.
- Joint fit with 109 stars and 101 controls (fit.log): mean |k| 1.11 (1.01-1.26), f_near 0.91 (0.67-0.97), lost count 3% (1-6%, before 2%).
  Three new sets with exchanged orbits give phi 0.19, 0.30, 0.45 and f_near 0.05, 0.14, 0.17; the three sets with 102 stars gave phi 0.68-0.84 and f_near 0.24-0.28. The spread between sets is large.

To repeat: build.py work <folder>; in it ingest.py, patch.py (needs one TESS-SPOC file of sector 77 in tess/), timing.py; table9.py; build.py root <folder> timing; then test9.py and fit9.py with AP_ROOT set to that folder.
