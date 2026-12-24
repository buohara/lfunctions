# W Against Published SU(N) Data (24 December 2026)

The readings are in [PREDICTIONS.md](PREDICTIONS.md), written before the tables were opened. `python3 mining/w-sun-data/compare.py` reproduces every number and holds the data with its sources.
M is the lightest glueball mass and σ the string tension, both from published continuum limits of lattice simulations.

| Reading | 3D | 4D | Verdict |
|---|---|---|---|
| A. The gap is the least D², M² ∝ Σf²/24 | misses by up to 400 % (SU(2) to SU(16)) | misses by up to 322 % (SU(2) to SU(12)) | fails: it grows as N/2, and the measured ratio falls |
| B. The gap is the distance from the label 0 to the adjoint, M²/σ = η C(adjoint)/C(fundamental) | SU(2) to SU(16): 0.4 % at most, χ² = 8.6 for 6; SO(4) to SO(16): 0.8 % at most; SO(3) misses by 8 % | SU(2) to SU(12): 3.5 % at most, χ² = 70 for 7; Sp(4) misses by 7.5 % | holds in 3D within the errors for SU(N); in 4D a rule good to a few percent and not exact |
| C. k = 2 strings, σ₂/σ₁ = 2(N − 2)/(N − 1) | 0.8 to 1.1 % in √σ | 1 to 5 % low, up to 4.6 errors | a rule good to a few percent and not exact |

One constant for each number of dimensions is fitted in B: η = 8.45 in 3D and 5.0 in 4D (SU(N) only). W does not give it yet.

**What the comparison says about the theorem.** In D² = (space part) + C(λ) + Σf²/24, the label part C(λ) is seen in the data and the constant Σf²/24 is not the gap of the gauge field.

**Known before.** B as a law is due to Hong, Lee, Lucini, Piai and Vadacchino, arXiv:1705.00286 (η = 5.41(12) in 4D and 8.444(15)(85) in 3D). C is the known Casimir scaling of strings. What W adds is where C(λ) comes from.

**SO(3).** Its fundamental label carries no centre charge, so its string can break; this explanation was given after the miss was seen.

**Failed earlier.** The ratios of the next states, 2 and 3 against 1.437 and 1.549 (TRIED.md).

**Next target.** The numbers 8.45 and 5.0. If W forces A, W gives them with nothing to fit.
