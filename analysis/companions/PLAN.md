# Mass and light of the companions: plan

Written 2026-12-28, before any companion mass of this sample was computed as a set. Seen before: the timing results of all 26 stars, the
estimates for TYC 9244-433-1 and TYC 2660-164-1 in the paper, and rough mental estimates for a few others while planning. It is an
exploration, not a blind test.

**Question.** For which stars does the size |k| of the delay tell a faint companion from a bright one, and is any companion too heavy to be so faint?

**Stars.** The 26 with an expected error of k of at most 0.5 (`late/first_test.csv`). Stars with a reduced chi-square above 3 for the orbit
(HD 63204, HD 75293, HD 210071, HD 87087, HD 81877) are computed but cannot be candidates.

**Inputs.** a0, parallax, period (DR4 orbit); M1 from `gaiadr4.nss_masses` with its errors and at least 10% error; for stars without it, from a
fit of M1 to absolute magnitude of the other stars, 15% error. Extinction from Gaia DR3 (ESP-HS, else GSP-Phot, else zero), error 0.15 mag.
Absolute G of a main-sequence star of given mass from the table of Pecaut & Mamajek, with 0.3 mag scatter for age.

**Model.** a1 = |k| a0; |k| = B/(B-b), B = M2/(M1+M2), b = share of the companion in the total light. M1 is lowered for the light of the companion.
S = a0/a_rel is compared with four kinds of companion: (1) faint main-sequence star (lower root), (2) bright main-sequence star (upper root),
(3) no light, (4) close pair of equal main-sequence stars. Each kind predicts |k|. 20,000 draws of the inputs per star.

**Rules.** A kind is excluded if the measured |k| differs from its prediction by more than 3 sigma (error of k and of the prediction together), or if it
has no solution in more than 99% of the draws. A star is a *candidate for a white dwarf or neutron star* only if both kinds of single main-sequence
companion and the close pair are excluded and k = 1 is not. A companion lighter than about 1 Msun with |k| near 1 is *undecided*: a dwarf that light is too faint to matter.

**Checks.** Injected systems of known kind recovered; scale of k: the DR4 mass flags; other primary masses (+-15%), other extinction, other mass-light table scatter.
Error of |k| is also inflated to 1.5 times to see which statements survive. Any candidate is compared with the DR4 epoch velocities.
