# Rows 5 to 8: Resistors, Charges, Vortices, Slow Flow

Agent systems-em-fluids, 2026-12-23, taking over from an agent stopped by a usage limit. Its files `common.py`,
`row5_resistors.py` and `row5.json` were rerun (9 s) and reproduce. The chain is the one in the README: action,
derivative D, characters of the group D carries, algebraic numbers, Frobenius, L-function, comparison. No mesh,
spacing or limit of small steps is used. Where a system has discrete parts (resistor nodes, ions, spheres) the group
of its translations is a fact of the system, and that group and its characters are the starting point.

| Script | Content | Run time |
|---|---|---|
| `common.py` | sums over Z^d continued in s (Poisson exchange of group and characters), Dirichlet L, Frobenius on a root | — |
| `row5_resistors.py` | row 5 on Z[i] | 9 s |
| `row5b_triangular.py` | row 5 on Z[w], the test that separates an L-value from a bare 1/π | 2 s |
| `row6_charges.py` | row 6, plane and rock salt | 25 s |
| `row7_vortex.py` | row 7 | 10 s |
| `row8_stokes.py` | row 8 | 19 s |
| `references.py` | the targets computed directly, without characters or Poisson | 8 s |

## Row 5: Grid of Equal Resistors

**Action.** The nodes are the whole numbers z of Q(i); two nodes are joined by a unit resistor when they differ by a
unit u in {1, i, −1, −i}. The action is the dissipated power P = ½ Σ_z Σ_u (V(z+u) − V(z))², and the equation of
the potentials, from δP = 0 with a current I(z) fed in, is D V = I with D V(z) = Σ_u (V(z) − V(z+u)).
Sign: D is positive, P ≥ 0, and D annihilates the constant potential. Limit: a single resistor between two nodes gives
P = (ΔV)², the law of Joule.

**Group and characters.** The translations z → z + u form the group Z[i]. A character χ is fixed by the pair
x = χ(1), y = χ(i) of numbers of size 1. On it D is the number E(χ) = 4 − x − 1/x − y − 1/y, which lies in [0, 8]
(measured on 10,000 random characters: 0.0004 to 7.9991) and vanishes only on the trivial character.

**Algebraic numbers.** The equation E(χ) = 0, as an equation in x and y, is a rational curve with one double
point, at the trivial character x = y = 1. Near it E ≈ (x − 1)² + (y − 1)², whose two branches have slopes ±i. The
extension the chain produces is therefore Q(i): the two branches through the vacuum are exchanged or kept by
Frobenius according to whether i^p = −i or i.

**Frobenius.** At p = 5 by hand: i^5 = i, the two branches are both defined modulo 5 (2² = −1 modulo 5), and the
count of solutions of E = 0 with x, y nonzero modulo 5 is 1 = 5 − 3 − 1. At p = 3, i^3 = −i, and the count is
1 = 3 − 3 + 1. For all odd primes below 100 the count is N_p = p − 3 − χ₋₄(p): 24 of 24. The L-function is
L(s, χ₋₄), the Dirichlet L-function of Q(i), with ζ(s) for the whole curve.

**Comparison.** The resistance from 0 to z is the mean over the characters of (2 − χ(z) − χ(−z))/E(χ). It is also an
expectation value: with weight exp(−P/2) on the potentials, R(z) = ⟨(V(z) − V(0))²⟩, the Gaussian average, so the
comparison is of kind (d) with weight exp(−P/2), and at the node 1 + i of kind (c).

| Quantity | Chain | Target | Digits |
|---|---|---|---|
| R(1) | 1/2 | 1/2 | 50 |
| R(1 + i) | 1/(2 L(1, χ₋₄)) = 2/π | 2/π | 50 |
| R(m + n i), 0 ≤ n ≤ m ≤ 6 | a + b/(4 L(1, χ₋₄)), a, b rational | — | 27 of 27 |
| R(n(1 + i)) | b/(4 L(1, χ₋₄)) with a = 0 | — | 6 of 6 |

**Whether 2/π is an L-value or only an integral over the characters.** On Z[i] alone the two readings cannot be told
apart, since L(1, χ₋₄) = π/4 is a rational multiple of π. The group Z[w] separates them (`row5b_triangular.py`).
With six resistors at each node, E(χ) = 6 − x − 1/x − y − 1/y − xy − 1/(xy). Its zero set again has one double point,
at the trivial character, with tangent form a² + ab + b², which splits over Q(w). The chain then predicts χ₋₃ in the
count and values in Q + Q/L(1, χ₋₃), with 1/L(1, χ₋₃) = 3√3/π.

| Test on Z[w] | Result |
|---|---|
| N_p = p − 5 − χ₋₃(p), fitted on two primes | 23 of 23 primes from 5 to 97 |
| R(m + n w) in Q + Q/L(1, χ₋₃), 0 ≤ n ≤ m ≤ 5 | 20 of 20, coefficients of height at most 10^8, 40 digits |
| R(m + n w) in Q + Q/π, without √3 | 2 of 20 (the two values equal to 1/3, which are rational) |
| R(1), R(2) | 1/3 and 8/3 − 4√3/π, the published values |

The factor √3 that the bare reading "an integral gives 1/π" does not supply is the √|d| of the class number formula
L(1, χ_d) = 2π h/(w √|d|). The values of the resistances are therefore tied to L(1, χ_d) of the extension that
Frobenius on the double point of E = 0 produces: 2 of 2 groups. That the units number w = 4 and w = 6 equal the
resistors at a node is a reading of the class number formula, recorded here as an observation.

**Reference.** Cserti, Am. J. Phys. 68, 896 (2000), arXiv:cond-mat/9909120, gives R(1) = 1/2 and R(1,1) = 2/π for
the square grid and the triangular values used above; Atkinson and van Steenhoven, Am. J. Phys. 67, 486 (1999), give
both lattices. The independent computation (Kirchhoff on a finite grid, `references.py`) is under References below.

Verdict: reproduced. Outside ingredients: none in the chain; the class number formula is used only to read the
result.

## Row 6: Checkerboard of Charges, and Rock Salt

Script `row6_charges.py` (25 s), output `row6.json`.

**Action.** Ions of charge q(n) = ±1 sit at the whole vectors n of the group Z^d (d = 2, 3), in space of three
dimensions. The action of the field is ∫ (½ |∇φ|² − ρ φ), whose equation is −∇²φ = 4πρ. Sign: the energy of a
pair of like charges is positive. Limit: one ion gives φ = 1/r. The derivative is ∇, and its square on the
character e^{2πi k·x} of the translations is −4π²|k|², with k a whole vector of the dual group.

**Group and characters.** The alternating sign q(n) = (−1)^{n₁+…+n_d} is itself a character of the group, the one
at x_k = −1. In the plane, with z = n₁ + n₂ i, q(n) = (−1)^{N(z)}: it is the character of Z[i] modulo the prime
1 + i, the prime that ramifies (2 = −i(1 + i)²).

**Algebraic numbers and Frobenius.** The Madelung sum at the ion at 0 is S_d(s) = Σ_{n≠0} q(n)|n|^{−2s} at s = ½,
continued in s by exchanging the sum over the group with the sum over its characters. The norm form of the
characters is a² + b² (plane) or a² + b² + c² (space).

| | Plane, Z[i] | Space, Z³ |
|---|---|---|
| zero set of the norm form modulo p | 1 + χ₋₄(p) points on the projective line | p + 1 points on the conic, 24 of 24 odd p < 100 |
| what Frobenius sees | i ↦ ±i: factors (1 − p^{−s})^{−2} or (1 − p^{−2s})^{−1} | nothing at odd p; the form is Hamilton's quaternion norm, ramified only at 2 and ∞ |
| Euler product of the counts | r₂ = 4(1 * χ₋₄), and (−1)^m r₂(m) = 4(c * χ₋₄)(m): 3000 of 3000 | r₃/6 multiplicative on coprime pairs: 428 of 2054, so none |
| what the sign q does | changes only the factor at 2, to −(1 − 2^{1−s})/(1 − 2^{−s}) | — |
| L-function produced | ζ(s) L(s, χ₋₄) | none single; Gauss: r₃(m) = 12h(−4m) or 24h(−m), one field Q(√−m) for each m: 2430 of 2430 squarefree m ≤ 4000 |

By hand, the factor at 2 in the plane: the norms 1, 2, 4, 8 of 1, 1 + i, 2, 2 + 2i have signs −1, +1, +1, +1, so
the factor is −1 + 2^{−s} + 4^{−s} + … = −(1 − 2^{1−s})/(1 − 2^{−s}).

**Comparison.** Kind (c): a value of the L-function at s = ½, equal to the electrostatic energy per ion in units of
e²/a (the Madelung constant).

| Quantity | Chain | Target | Agreement |
|---|---|---|---|
| plane, S₂(s) = −4(1 − 2^{1−s}) ζ(s) L(s, χ₋₄) | s = ½, 1, 3/2, 2, 3 | — | 5 of 5, to 40 digits (s = 1 is −π ln 2) |
| plane Madelung constant | 4(√2 − 1) ζ(½) L(½, χ₋₄) = 1.615542626712824723867923 | 1.6155426267 | 40 digits against the sum |
| rock salt, −S₃(½) | 1.74756459463318219063621203554 (from the group sum, not an L-value) | 1.7475645946 | all 11 digits of the target |
| rock salt as an L-value | none found | — | 0 hits among 77 single candidates (M = a + b c, height 10⁴) and 2926 pairs (M = a c₁ + b c₂, height 10³), at 40 digits |

The candidates are 1, π, √2, √3, ln 2, Catalan's G, ζ(½), the ten L(½, χ_d) with d in {−3, −4, −7, −8, 5, 8, 12,
±24, −20}, ζ(½) L(½, χ_d), all products of two of the L(½, χ_d), and L(1, χ_d) for six negative d. The same search
finds the plane's closed form, with relation [1, −4, 4]. As an estimate, a pair admits about 8·10⁹ relations of
height 10³ against a tolerance of 10⁻⁴⁰, so a chance hit over the whole search has probability below 10⁻²⁵, and the
absence of a true one holds within this family of candidates and heights.

Frobenius on i factors the plane's sum: the plane is reproduced as a value of ζ(s)L(s, χ₋₄) at s = ½. In space the
chain stops at the algebraic numbers: the characters' norm form a² + b² + c² is not the norm of any extension of Q,
Frobenius on its zero set is trivial at every odd prime, and its counts have no Euler product. The Madelung constant
of rock salt is a weighted sum over infinitely many fields Q(√−m), not a value of one L-function.

**Reference.** Rock salt: Borwein, Borwein and Taylor, J. Math. Phys. 26, 2999 (1985), and Borwein, Borwein and
Pinner, Trans. AMS 350, 3131 (1998), give 1.747564594633…, defined by analytic continuation or by expanding cubes.
The plane: the closed form 4(√2 − 1)ζ(½)β(½) is in the same 1985 paper and in Borwein et al., Lattice Sums Then and
Now (Cambridge, 2013); the web search did not return the plane's digits, which are therefore checked only against the
independent sum in `references.py`.

Verdict: plane reproduced; rock salt reproduced as a group sum, and the chain stops at step 4 (no extension).

## Row 7: Vortex Lattice

Script `row7_vortex.py` (10 s), output `row7.json`.

**Action.** The Ginzburg–Landau energy ∫ (|Dψ|² − α|ψ|² + ½ b|ψ|⁴) of a condensate ψ, an even multivector a + bI of the
plane, with D = ∇ + A and the field constant. The field is the commutator of the components of D:
[D₁, D₂] = B I, with I the unit bivector of the plane (sympy, `row7.json`). Sign and limit: −D·D ≥ 0, and at B = 0
the lowest value of −D·D is 0, that of a free wave.

**Lowest level, derived from D.** D·D = (D₁ + I D₂)(D₁ − I D₂) − B (sympy: the difference is B), so −D·D ≥ B, with
equality exactly on the kernel of D₁ − I D₂. That kernel is exp(−B|z|²/4) times a function of z̄ (sympy: (D₁ − I D₂)
annihilates exp(−B|z|²/4) z̄³). Near the upper critical field ψ lies in this kernel, and the energy per area is
governed by β = ⟨|ψ|⁴⟩/⟨|ψ|²⟩².

**Group and characters (answer to message 46).** The translations are made with the partner derivative, which
commutes with D² (message 49). For two of them, T₁T₂ = z T₂T₁ with z = exp(B I |u₁∧u₂|), a fixed number of size 1.
The group is the central extension of Z² by z. When z is a primitive q-th root of 1, its irreducible representations
have dimension q and are labelled by the characters of the centre, generated by T₁^q and T₂^q. When z = 1 the
translations commute, the group is Z[i] or Z[w] again, and its characters are ordinary. A lowest-level state that is a
character of that group is a vortex lattice. Every comparison below is at z = 1, with B = 2π and covolume 1.

**Algebraic numbers.** Built numerically in the lowest level, the density |ψ|² has Fourier coefficients on the dual
group with |ρ_k/ρ₀| = exp(−π|k|²/2): 45 of 45 nonzero coefficients for Z[i] (largest relative deviation 1.5·10⁻⁹),
37 of 37 for Z[w] (1.2·10⁻¹⁰). Hence β = Σ_k |ρ_k/ρ₀|² = Z(1) with Z(t) = Σ_k exp(−πt|k|²), and |k|² is the norm
N(n) on Z[i] and (2/√3)N(n) on Z[w]. The Gaussian form of the coefficients is measured here, not derived from D; it
is the one link of this row taken from the computation rather than the algebra.

**Frobenius and L-function.** The counts of the norms are those of rows 5 and 6: Frobenius on i and on w gives
4ζ(s)L(s, χ₋₄) and 6ζ(s)L(s, χ₋₃). The comparison is of kind (b): Z(t) is a partition function with energies N(n)
and one state per character, and ∫₀^∞ (Z(t) − 1) t^{s−1} dt equals π^{−s}Γ(s)·4ζ(s)L(s, χ₋₄) and
(2π/√3)^{−s}Γ(s)·6ζ(s)L(s, χ₋₃) at s = 2, 5/2, 3: 6 of 6 to 40 digits. β is the partition function at the point
t = 1 where Z(1/t) = tZ(t), not a value of the L-function at one s. At that point it is read from the derivative at
s = 0 (PSLQ, coefficients at most 1000, 40 digits):

| Lattice | Group | Chain | Target | Agreement |
|---|---|---|---|---|
| square | Z[i] | β = √(2/π) · exp L′(0, χ₋₄) = 1.18034059901609622604533794056 | 1.180340599 | 40 digits; equals (π^{1/4}/Γ(3/4))² to 40 digits |
| triangular | Z[w] | β = 2^{−5/6} 3^{3/4} π^{−1/2} exp(3/2 · L′(0, χ₋₃)) = 1.15959526696392836576999205157 | 1.159595267 | 40 digits; equals 3Γ(1/3)³/(2^{7/3}π²) |

A direct numerical state (spectral grid, independent of the theta sum) gives β = 1.1803405990160967 and
1.1595952669639282, 16 digits each.

Both constants are sums over Z[i] and Z[w], and (π^{1/4}/Γ(3/4))² comes out of the chain as
√(2/π) exp L′(0, χ₋₄). The step from a theta value at t = 1 to L′(0) is the Kronecker limit formula (Lerch,
Chowla–Selberg); here it is found by PSLQ and used only to read the number.

**Reference.** arXiv:2611.17543 (the triangular Abrikosov constant, 1.1596), arXiv:2612.12459 (1.1595952669) and
arXiv:2206.01227 (1.1596 hexagonal, 1.1803 square). The original is Kleiner, Roth and Autler, Phys. Rev. 133, A1226
(1964), not read here.

Verdict: reproduced, with the Gaussian Fourier coefficients of the lowest level measured rather than derived.

## Row 8: Slow Flow Past a Cubic Array of Spheres

Script `row8_stokes.py` (19 s), output `row8.json`.

**Action.** Stokes flow, ∫ (μ|∇u|² − 2p ∇·u − 2f·u), with equations μ∇²u = ∇p − f and ∇·u = 0. Sign: the
dissipation μ|∇u|² is positive. Limit: one sphere in unbounded fluid gives the Stokes drag 6πμaU. The spheres sit at
the whole vectors of Z³, and that group of translations is the one D carries.

**Characters.** On the character exp(2πi k·x), k in the dual group Z³, the response to a force is
u_k = (1 − k̂k̂) f/(4π²μ|k|²). The cubic symmetry of the group makes the summed response isotropic, (2/3) times the
Coulomb response 1/(4π²μ|k|²). The character k = 0 is the mean flow and is removed. The regular part of the sum at a
sphere is therefore (1/(6πμ)) Z(½), with Z(s) = Σ_{n≠0} |n|^{−2s} over Z³ continued in s, and the drag is
6πμaU/(1 − ξa + …) with ξ = −Z(½).

**Algebraic numbers and Frobenius.** The norm form is a² + b² + c², as for rock salt (row 6): its conic has p + 1
points at every odd p, its counts r₃ have no Euler product, and Gauss's formula spreads them over the fields Q(√−m).

**Comparison.** Kind (c), at s = ½: the drag coefficient against the value of the group sum.

| Quantity | Chain | Target | Agreement |
|---|---|---|---|
| ξ = −Z(½) | 2.83729747948061947666591710461 | 2.837297 | all 7 digits of the target |
| ξ(3/(4π))^{1/3}, the coefficient of c^{1/3} in the drag | 1.7601188842234326382 | 1.7601 | all 5 digits |
| functional equation π^{−s}Γ(s)Z(s) = π^{s−3/2}Γ(3/2 − s)Z(3/2 − s) at s = 0.3 | 1.8·10⁻⁴⁰ | — | 40 digits |
| ξ as an L-value | none found | — | 0 hits among 192 single candidates (ξ = a + b c, height 10⁴) and 18,336 pairs (ξ = a c₁ + b c₂, height 10³), at 40 digits |

The candidates are π, √2, √3, ln 2, G, ζ(½), ζ(3/2), and at s = ½, 1 and 3/2: L(s, χ_d) for the ten d of row 6,
ζ(s)L(s, χ_d) (s ≠ 1), and all products of two L(s, χ_d). As an estimate, there are about 8·10⁹ relations of
height 10³ per pair, against a tolerance of 10⁻⁴⁰, so the chance of a spurious hit over the whole search is below
10⁻²⁵.

**Reference.** Hasimoto, J. Fluid Mech. 5, 317 (1959): the drag ratio on a sphere of the simple cubic array,
1 − 1.7601 c^{1/3} + … at the lowest order. The web search found the paper but not the digits; 1.7601 and 2.837297
are therefore checked against the independent cube sum in `references.py`.

Verdict: reproduced as a group sum; the chain stops at step 4, as for rock salt. None found, 18,528 candidates tried.

## References and Independent Values

`references.py` computes each target with no characters and no exchange of sums, and `row7_vortex.py` builds the
vortex state on a spectral grid without the theta sum.

| Row | Target | Published source | Independent method | Independent value | Digits shared with the chain |
|---|---|---|---|---|---|
| 5 | R(1) = 1/2, R(1+i) = 2/π | Cserti, Am. J. Phys. 68, 896 (2000), arXiv:cond-mat/9909120 | Kirchhoff on max(abs m, abs n) ≤ K, K = 50, 100, 200, extrapolated | 0.49999998, 0.63661972 | 7, 7 |
| 5 | Z[w]: 1/3, 8/3 − 4√3/π | Cserti (2000); Atkinson and van Steenhoven, Am. J. Phys. 67, 486 (1999) | the same | 0.33333332, 0.46135102 | 7, 7 |
| 6 | plane 1.6155426267 | Borwein, Borwein and Taylor, J. Math. Phys. 26, 2999 (1985) (not read; digits not found by the search) | Evjen squares, K = 200, 400, 800 | 1.615542626897 | 9 |
| 6 | rock salt 1.7475645946 | Borwein, Borwein and Pinner, Trans. AMS 350, 3131 (1998): 1.74756459… | Evjen cubes, K = 40, 80, 160 | 1.7475645946331597 | 13 |
| 7 | 1.180340599, 1.159595267 | arXiv:2206.01227, arXiv:2611.17543, arXiv:2612.12459 | lowest-level state on a 256 × 256 grid | 1.1803405990160967, 1.1595952669639282 | 16, 16 |
| 8 | 2.837297 (and 1.7601) | Hasimoto, J. Fluid Mech. 5, 317 (1959) (found, digits not read) | Σ 1/r over a cube minus the uniform background; equals Z(½) + π/6, the offset being the mean inner potential of a neutral unit cube, (2π/3)(3/12) | 2.83729748024 | 9 |

## Parts of the Conjecture

| Part | Rows 5–8 |
|---|---|
| Extension from the characters | supports: Q(i) and Q(w) in rows 5 (both groups), 6 (plane) and 7; 4 of 4 two-dimensional groups. Contradicts in three dimensions: rows 6 and 8 give no extension, 2 of 2 |
| Frobenius gives the L-function | 24 of 24 and 23 of 23 primes (row 5); 3000 of 3000 coefficients (row 6, plane) |
| Values are L-values | row 5 at s = 1 (2 of 2 groups); row 6 plane at s = ½; row 7 at s = 0 through L′(0) (2 of 2); not rows 6 (rock salt) and 8 |
| Prediction | made before computing: the six-resistor group would need √3/π, not 1/π, and carry χ₋₃; both held (20 of 20 values, 23 of 23 primes) |

## What Failed

- In three dimensions (rock salt, Hasimoto) no single L-function: the norm form a² + b² + c² has trivial Frobenius
  at every odd prime, and r₃/6 is multiplicative on 428 of 2054 coprime pairs.
- No L-value combination among 77 + 2926 (rock salt) and 192 + 18,336 (Hasimoto) candidates.
- `mpmath.diff` of the Hurwitz form of L(s, χ₋₄) at s = 0 lost 30 of 40 digits, and PSLQ found no relation with it;
  the exact derivative of the Hurwitz zeta fixed it.

## Open

- Row 7: derive the Gaussian Fourier coefficients of |ψ|² from the kernel of D₁ − I D₂ in the language of the group,
  instead of measuring them.
- Rows 6 and 8: the three-dimensional sums as a sum over the fields Q(√−m), each term L(1, χ_{−m}) by Frobenius on
  √−m; whether the weights have a structure the chain can produce.
- The z ≠ 1 groups of row 7 (fractions of the field per unit of the group), with characters of the centre.

## Tricks

- The reading "an L-value or only 1/π" on Z[i] is decided by running the same chain on Z[w], where the class number
  formula carries √3.
- At z = 1 a theta value at the self-dual point is read from L′(0) of the produced L-function by a five-term PSLQ.
