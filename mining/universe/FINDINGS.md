# The Expanding Universe

23 December 2026, run in the main session. The predictions are in the header of [universe.py](universe.py) and were
written before the run (about 3 s). Units c = 1/H₀ = 1, and u = 1 + z = 1/a. Flat space; the densities are inputs.

## The Chain

| Step | Content |
|---|---|
| Action | Einstein–Hilbert with Λ and matter of density a⁻³, on the metric N²dt² − a²dx² |
| Derivative | D = h(∇) + Ω with h(e_i) = (1/a) e_i. Varying N gives 3(ȧ/a)² = ρ + Λ, and the metric gives G_tt = 3(ȧ/a)²; both exact |
| Characters | D commutes with the translations of space, so they are exp(I k·x); light has the phase k(x − η), η = ∫dt/a |
| Numbers | η = ∫ du/Y on the elliptic curve Y² = Ωₘu³ + Ω_Λ. The map u → ωu preserves it: complex multiplication by Z[ω] |
| Frobenius | a_p = 0 at p ≡ 2 (mod 3) |
| L-function | after a real change of scale, that of y² = x³ + 1, 36.a |

By hand at p = 5: every number is a cube once modulo 5, so Y² = Ωₘu³ + Ω_Λ has 5 solutions and a₅ = 0.

## Results

| Prediction | Cases |
|---|---|
| a_p = 0 at every good p ≡ 2 (mod 3), for Ωₘ = n/40 | 1,200 of 1,200; 0 of 1,068 at p ≡ 1 |
| The big bang is the zero of the group and the infinite future, u = 0, is a point of order 3 | 28 of 28 curves |
| Conformal time from the big bang to the infinite future = 4 L(36.a, 1) Ωₘ^(−1/3) Ω_Λ^(−1/6) | 39 of 39, 22 digits |
| Exactly half of it has passed at Ωₘu³ = 8Ω_Λ, a point of order 6 | 39 of 39, 22 digits |
| Today is the rational point (1, 1), of infinite order except at Ωₘ = 8/9 | all fractions with denominator up to 60 |
| Dark energy with w = −2/3: a_p = 0 at every good p ≡ 3 (mod 4), complex multiplication by Z[i] | 1,185 of 1,185; 0 of 1,083 at p ≡ 1 |
| Radiation keeps an elliptic curve and destroys the multiplication | j is not a whole number at Ω_r = 9 × 10⁻⁵ |

## Measured Numbers

Inputs: H₀ = 67.36, Ωₘ = 0.3153, z* = 1089.92, r_d = 147.09 Mpc (Planck 2018, arXiv:1807.06209, Table 2, read), and the
standard radiation density 4.18 × 10⁻⁵/h².

| Quantity | Computed | Published |
|---|---|---|
| age | 13.795 Gyr with radiation, 13.801 without | 13.797 ± 0.023 (Planck; the same inputs, so a check of the equation) |
| distance to the microwave background | 13,867 Mpc with radiation, 13,935 without | r*/θ* = 13,873 Mpc (Planck) |
| half of all conformal time | z = 1.590 | |
| share of conformal time already passed | 0.738 (matter and Λ only) | |

Distances D_M/r_d against DESI DR2 (arXiv:2503.14738, table of results, read):

| z | 0.510 | 0.706 | 0.934 | 1.321 | 1.484 | 2.330 |
|---|---|---|---|---|---|---|
| computed | 13.501 | 17.701 | 21.994 | 28.080 | 30.274 | 39.179 |
| DESI | 13.588 ± 0.167 | 17.351 ± 0.177 | 21.576 ± 0.152 | 27.601 ± 0.318 | 30.512 ± 0.760 | 38.988 ± 0.531 |
| difference in σ | −0.5 | +2.0 | +2.8 | +1.5 | −0.3 | +0.4 |

Three of six agree within 1σ, and the largest difference is 2.8σ. The computed values use Planck's densities with a
constant Λ and nothing was fitted; errors of the inputs are not included.

## Known and Gained

- Known: the elliptic curve, j = 0 and the Γ-function formula for the end of conformal time (Coquereaux,
  arXiv:1411.2192, read in part); the complex multiplication and the order 3 of the future (Kraniotis and Whitehouse,
  gr-qc/0105022, read in part). Prediction 1 and 2 are therefore rediscoveries.
- Not found in these two papers: the total as an L-value, the half-way point of order 6, today as a rational
  point, and Z[i] at w = −2/3. No wider search was made.
- The field Q(ω) follows from the density a⁻³ of matter, that is from the three dimensions of space. It does not by
  itself connect the universe to SU(3).
- The chain does not predict Ωₘ or Ω_Λ, and it does not say what dark matter or dark energy are.
