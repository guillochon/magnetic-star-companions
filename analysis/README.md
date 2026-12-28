# Analysis

Run every script from a work folder that holds `clock.py` and a subfolder `v2/` with the files of `scripts/` and `inputs/`
(the scripts use paths such as `v2/toc/`). `timing/` holds the reduced timing (copy to `v2/toc/`), so the light curves are not needed to redo the test.

Order: `ingest.py <list of TIC>` (downloads, bins) -> `patch.py` (amendment 1) -> `timing.py` -> `blind.py` (the registered test)
-> `ctrl.py`, `swap.py`, `robust.py` (checks) -> `getep.py`, `getpc.py`, `getrv.py` (DR4 epoch data) -> `rv2.py`, `rvdr4.py` (velocities)
-> `final3.py` (Table 1) -> `astro.py`, `jfit.py`, `jnull.py`, `hd64369fig.py` (HD 64369) -> `figdata.py`, then `make_tables.py` and `paper/figures/make_*.py`.

`PREREGISTRATION.md` is the dated test plan and its one amendment. `rv.py` holds the first velocity measurement, which was biased to zero; only its orbit fit is still used.
`joint.py` and `null.py` are an earlier fit to the DR4 acceleration values, superseded by `jfit.py` and `jnull.py`.

The binned light curves are in `lightcurves/` on the author's computer only (82 MB, not in git); copy them to `v2/lc2/`. `ingest.py` and `patch.py` rebuild them.

`population/` is the fit of all 102 timed stars with orbits: `PLAN.md`, `RESULTS.md`, `run.py` (commands), `popfit.py` (model). It runs in place. `make_table.py` writes `paper/tab_population.tex`.

`rematch/` is the match of the catalog to DR4 by position, made after the timing analysis, with the old and new counts.

`new9/` is the third test, of the stars with accepted orbits that only the position match finds, and the joint fit of all 109 stars.

`replication/` is the fourth test, on 57 stars from other catalogs: `PLAN.md`, `RESULTS.md`, `sample.py` (selection), `period.py` (rotation periods), `run.py`, `lam.py`, `cal.py` (test, power, calibration), `mkroot.py` and `fitall.py` (joint fit of all 166 stars, used in the paper).

`late/` is the prediction test on TESS sectors 100-111: `PLAN.md`, `RESULTS.md`, `ingest.py`, `merge.py` (then `scripts/timing.py`), `checks.py`, `test.py`. It also holds the joint fit used in the paper, the velocities of two new stars and the test of the Gaia photometry.

`companions/` compares the size of the delay with the DR4 orbit and the light of each system to find the mass and light of the companion: `PLAN.md`, `RESULTS.md`, `companions.py`, `checks.py`, `heavy.py` (the four heaviest), then `figdata.py`, which writes `paper/tab_companions.tex`, `paper/tab_heavy.tex` and the figure data.

`review1/` holds the calculations made for the first review: finer calibration of the group tests, the group tests with real control timing, the clock of sectors 87-99, and HD 64369 with a drifting rotation period.
