# Two Open Steps: The Twist by χ₋₄ and the Orbit From D

23 December 2026, run in the main session. The predictions are in the headers of the scripts and were written before
the runs.

## The Twist by χ₋₄ (Rows 9 and 12)

The curve of characters is C_E: X + 1/X + Y + 1/Y = E, with the form w = dX/(X(Y − 1/Y)). A wave that turns has
|X| = 1, so X is an element of norm 1 in Q(i), X = (1 + iu)/(1 − iu), and conjugation in Q(i) sends X to 1/X. A wave
that decays has X real.

| Waves | Conjugation | On w | Curve | Where |
|---|---|---|---|---|
| X turns, Y decays | (X, Y) → (1/X, Y) | w → −w | C_E twisted by χ₋₄ | the response |
| both turn | (X, Y) → (1/X, 1/Y) | w → w | C_E itself | the density of states, inside the band |

The response at one point is the integral over the turning X, after the integral over Y has picked the decaying
solution. The twist is therefore the field Q(i) of the turning characters.

| Prediction | Cases |
|---|---|
| Solutions with X of norm 1 and Y in F_p: p + c − χ₋₄(p) a_p; with both of norm 1: p + c − a_p; c = −3 at p ≡ 1 and 1 at p ≡ 3 (mod 4) | 471 of 471 each; the 247 at p ≡ 3 (mod 4) are the ones that test it |
| Outside the band, response = r · period of the twist / π, r = 1/2 for odd E and 1/4 for even E | 36 of 36, E = 5 to 40 |
| Inside the band, density of states = period of C_E / (4π²), without a twist | 3 of 3, E = 1, 2, 3 |
| Inside the band, principal value of the response = r · period of the twist / π | 3 of 3 |

At energy 1 the density of states is 4 L(C₁, 1)/π² = 0.141910758062199. The failure of round 2 at E = 3 is explained:
the period is there, 0.304143469804751 = period/(2π), and L(C₃ ⊗ χ₋₄, 1) = 0. The same holds at E = 11 and 13. The exact
statement is about the period, and the L-value replaces it where it is not 0. Row 12 follows, since its response is that
of row 9 at the energy P_q(E₀).

By hand at E = 5, p = 7, where a₇ = 0: both counts are 7 + 1 = 8.

The elliptic integrals 2K(4/E)/(πE) and K(√(1 − E²/16))/(2π²) are classical, and so is the rationality of L(1)/period.
The reading of the twist as the field of the turning characters was not searched for in the literature.
Hopping between nearest atoms remains part of the model. Script: [twist.py](twist.py), under 1 s.

## The Orbit From D (Row 26)

The system is a test body, and its action is −m ∫ |v| dτ with v = h⁻¹(dx/dτ). The equation of this action is
v·D v = 0, with the D of gauge theory gravity: dv/dτ + Ω(v)·v = 0. No wave of short wavelength enters.

| Check, exact | Result |
|---|---|
| E = v₀ − √(2M/r) v₁, L = r v₃ and v² are conserved by v·D v = 0 | 0, 0, 0 |
| E and L are the momenta of the action, in coordinates | yes |
| elimination gives (du/dφ)² = 2Mu³ − u² + 2Mu/L² + (E² − 1)/L² | yes |

The three other choices of sign in Ω fail to conserve E, so the check is sensitive to the signs.

The precession from L(E, 1) was set against the closed formula of Darwin, 4√(p/(p − 6 + 2e)) K − 2π: the ratio is
rational at 65 of 65 orbits of rank 0 with whole turning radii up to 40M and conductor up to 20,000. For the orbit
between 13M and 5M both give 11.21678800049255470029546. Scripts: [orbit_from_D.py](orbit_from_D.py),
[darwin.py](darwin.py).

The Dirac wave in this field is a different system, and its short-wavelength limit is not needed for the orbits.

## Next Targets

The derivative of the spinning mass; the conformal algebra Cl(4,1) on both systems, which was not tried here.
