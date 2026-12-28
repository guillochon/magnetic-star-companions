# Mass and light of the companions: results

2026-12-28. Plan: `PLAN.md`. Method: the orbit and light together (the "triage" of Shahaf et al. 2019) with |k| from timing added. In the paper: Sections 3.6 and 5 (`figdata.py` writes its tables and figure data).

**Two solutions, and timing picks one.** The photocenter orbit alone allows a faint light companion or a bright heavy one. Of the 26 stars, 21 follow
their orbit (reduced chi-square at most 3). A first pass took the DR4 orbits as exact when fitting k; the numbers here and in the paper use orbits drawn from the DR4
errors and correlations, weighted by their fit to the timing (`fitk`). Timing decides in 10 stars, in all variants:
- 8 have a faint companion of 0.2-0.7 Msun: J192135.14+440302.4, HD 151199, HD 213871, HD 63728, HD 82917, BD-14 1598, BD-21 2641, HD 53695. A red dwarf and a white dwarf cannot be told apart.
- 2 have a bright one: TYC 9244-433-1 (Renson 35520), 1.94 Msun and 23% of the light; TYC 2660-164-1 (Renson 51500), 1.47 Msun (1.31-1.76), 23%.
  The DR4 velocities of the second do not follow the orbit (`late/RESULTS.md`), so it stays unconfirmed.
HD 102454 lies at the 3 sigma limit and counts as undecided, with nine others and HD 69193. (The first pass had HD 248784 as faint too.)

**Pre-set candidate rule: none.** No star passes the rule for a white dwarf or neutron star, because a close pair of faint dwarfs always remains possible.

**Companions too heavy for a single normal star: 4 of 162 orbits** (`astrometry_only.txt`; from astrometry alone). `heavy.py`, exploratory, chosen after the plan:

| Star | dark mass (Msun) | k timing | k velocities (DR4) | |
|---|---|---|---|---|
| Renson 640 = HIP 2418 | 1.92 (1.65-2.05) | 1.13 +- 0.12 | 1.14 +- 0.23 | sign and size agree |
| Renson 25844 = HIP 50787 | 1.40 (1.32-1.47) | 1.08 +- 0.19 | 1.07 +- 0.07 | sign and size agree |
| HD 307699 | 1.88 (1.73-2.04) | 2.02 +- 0.64 | 0.87 +- 1.46 | too imprecise |
| HD 69193 | 2.10 (1.98-2.22) | -1.37 +- 0.24 | 0.32 +- 0.34 | timing and velocities disagree |

For the first two the companion gives little light and the mass stands on two methods. What remains: a close pair of dwarfs (about 2 x 0.97 and 2 x 0.72 Msun), so a triple
system, or a compact object: a neutron star at 1.9 Msun; a neutron star or very massive white dwarf at 1.4 Msun. Triples are the more ordinary explanation.
Timing and Gaia cannot separate these: such a pair gives 1-2% of the light and changes k by 2-5%. These two stars have five usable sectors, below the six the main test required.

**Checks.** `inject*.txt`: 916 made systems, true kind wrongly excluded in 8 (0.9%); none of the luminous kinds called a candidate, but only 16 of 251 dark companions were: the rule has little power, so its empty result says little about how many dark companions there are. `variants*.txt`: other M1 (+-15%), extinction (+-0.2 mag), errors of k x 1.5.
A first version of the root search missed companions below 9% of the primary mass and listed six light companions as misfits; fixed before these results.

**Limits.** M1 comes from DR4 (`nss_masses`, isochrones for normal stars); the peculiar spectra of these stars can bias it. The dwarf table is for normal stars. Velocities are fitted with two harmonics of the rotation.
