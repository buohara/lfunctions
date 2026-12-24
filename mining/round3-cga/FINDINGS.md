# Rock Salt and Slow Flow Through Conformal Geometric Algebra

Agent round3-cga, 2026-12-23. Rows 6 (rock salt, Madelung 1.7475645946) and 8 (Hasimoto, 2.837297). Sections are
added as each part is finished.

## Predictions Written Before Computing

Written before `cone_sums.py` and `mirror.py` were run.

**The object.** In Cl(4,1) a point x of R³ is the null vector X = e₀ + x + ½x² e∞, and X·Y = −½|x − y|². Written
with whole coordinates, the null vectors of the ions are n = (u, x, v) with Q(n) = x² − uv = 0: the ion at x ∈ Z³ is
(1, x, x²), the point at infinity is (0, 0, 1), and a primitive null vector with u > 1 is the rational point x/u.

**P1. The group.** The integer conformal rotors are the rotors of Cl(4,1) that preserve the whole vectors of Q, the
group O(Q, Z). It holds the translations by Z³, n = (u, x, v) ↦ (u, x + u b, v + 2 b·x + u b²), the 48 symmetries of
the cube, and the inversion (u, x, v) ↦ (v, x, u), which sends x to x/x². In the language of Vahlen it is a group of
2×2 matrices over the quaternions acting on hyperbolic four-space H⁴, whose boundary is R³.

**P2. Its characters and their numbers.** The Eisenstein series of this group at the cusp ∞ is
E(Y, s) = Σ over primitive null n of (−n·Y)^(−s), Y a point of H⁴ at height t above x₀. Its Fourier expansion under the
translations is labelled by the characters k ∈ Z³. The coefficient at k is a Dirichlet series in u,
D_k(w) = Σ_u S_u(k) u^(−w), with S_u(k) = Σ over primitive r mod u with u | r² of exp(2πi k·r/u). Prediction: D_k has an
Euler product (the condition u | r² is preserved by r ↦ a r with a a unit mod u). For k = 0 the factors are ratios of
ζ alone. For k ≠ 0 with m = k², the factor at an odd prime p ∤ m holds χ₋ₘ(p) = (−m/p): Frobenius on √−m. So the one
Eisenstein series of the integer conformal rotors carries, as its Fourier coefficients, the field Q(√−m) of every shell,
indexed by the characters k themselves.

**P3. What the sum over m becomes.** The sum over m becomes the Fourier expansion of that one Eisenstein series in the
characters k. The constants of Madelung and Hasimoto are not single coefficients of it.

**P4. The mirror and the value.** On a density of conformal weight 3/2, f(x) ↦ |x|^(−3) f(x/x²), the inversion rotor
sends r^(−2s) to r^(−2(3/2 − s)): the mirror s ↦ 3/2 − s of each power. The lattice is not preserved by the inversion,
so the mirror of the lattice sum is expected to need the dual group of the characters (Poisson summation), and the
translation rotor by h = ½(1, 1, 1) to carry the alternating sign of rock salt to the coset Z³ + h. Prediction: with
the numbers of vectors r₃(N) generated from the shell L-functions of round 2 (class number from L(1, χ₋ₘ) as a finite
character sum, then the rule along squares), and no direct count of vectors, the mirror gives M and ξ to 25 digits or
more, and caesium chloride and the plane checkerboard, not used to set it up, to the same accuracy.

**P5 (added after P2 passed in three dimensions, before the runs in two and four).** The form x² − uv has rank n + 2 on
Rⁿ. In three dimensions the rank is odd and the character of the Fourier coefficient at k is χ₋ₘ, which moves with
the shell. With even rank the character should be fixed by the form: χ₋₄(p) in two dimensions (rank 4, the form
x₁² + x₂² − uv of discriminant −4 up to squares) and the trivial character in four (rank 6). That is the conformal
reason that the plane and four dimensions have one L-function and three dimensions has one per shell.

**P6 (added after P2 and P5 passed, before `lift.py`).** P2 gives D_k(s) = L(s − 1, χ₋ₘ)/(ζ(s) ζ(2s − 2)) away from
the primes dividing 2m. At s = 2 the coefficient holds L(1, χ₋ₘ), which is the number of vectors of the shell up to
√m/π. Prediction: D_k(2) · |k| / r₃(k²) depends on k only through m modulo 8 (as the factor c₂ of round 2 does), for
every k, squarefree or not. Then E(Y, 2) is a lift of θ³ to H⁴, and at s = 2 the Bessel function of the coefficient is
K_{1/2}, an exponential: the coefficient at k is a multiple of (r₃(m)/√m) e^(−2π√m t).

| Script | Content | Run time |
|---|---|---|
| `cone_sums.py` | S_u(k) for u < 50 and five prime cubes; multiplicativity in u | 1 s |
| `cone_dims.py` | the local factors in two, three and four dimensions, with the tally of P2 and P5 | 1 s |
| `lift.py` | D_k(2) against r₃(k²) for 37 characters k (P6) | 5 s |
| `mirror.py` | rock salt, Hasimoto, caesium chloride and the plane checkerboard from the shell data (P4) | 2 s |

## Literature Verdicts

| Question | Verdict |
|---|---|
| Eisenstein series of the Vahlen group on upper half-space with explicit Fourier coefficients | known: Constales, Kraußhar and Ryan, arXiv:math/0602500, and Kraußhar, arXiv:math/0401197; their coefficients are Bessel functions times sums over the lattice, with Epstein-type series. The quadratic character of the coefficient at k was not found stated there in the search. |
| Coefficients of orthogonal Eisenstein series as L-functions of quadratic characters | known in kind (Shurman, Pacific J. Math. 168 (1995); arXiv:2212.09341 for O(2, n + 2)): odd rank gives the character of the discriminant times the norm of k. |
| Eisenstein series of O(4,1) as a lift of θ³ | known in kind as the Maass and Oda lifts of half-integral weight forms; the statement for this lattice was not found. |
| The three-dimensional Epstein sum as a single coefficient | not found, and P3 says it is not one. |

## 1. The Integer Conformal Rotors and Their Characters (P1, P2, P5)

**The object.** The ion at x is the null vector (1, x, x²) of Q = x² − uv. A primitive null vector (u, x, v) with
u ≥ 1 is the rational point x/u, and the translation rotor by b sends (u, x, v) to (u, x + ub, v + 2b·x + ub²). For a
point Y of H⁴ at height t above x₀, −n·Y = u(|x₀ − x/u|² + t²)/(2t). Each class r mod u gives a sum over Z³, whose
Fourier expansion in the characters k gives

  E(Y, s) = (2t)^s [ 1 + Σ_k exp(2πi k·x₀) ĝ_s(k, t) D_{−k}(s) ],  D_k(s) = Σ_u S_u(k) u^(−s),

with ĝ_s the Fourier transform of (y² + t²)^(−s), a K-Bessel function.

**Result.** S_u(k) is an integer and multiplicative in u, 400 of 400 composite u < 50. At an odd prime p ∤ m, m = k²,
the local factor is

  1 + S_p X + S_{p²} X² + S_{p³} X³ = (1 − X)(1 + χ₋ₘ(p) p X),   44 of 44 (p = 3 to 11),

so D_k(s) = L(s − 1, χ₋ₘ) / (ζ(s) ζ(2s − 2)) up to the factors at p | 2m. At p ∥ m the factor is (1 − X)(1 − p²X²),
read at p = 3 and tested at p = 5, 7, 9 of 9. P2 holds: the one Eisenstein series of the integer conformal rotors carries the field
Q(√−m) of every shell as its Fourier coefficient, labelled by the character k.

By hand, k = (1, 0, 0), m = 1, p = 3. A residue r mod 3 has r_i² ∈ {0, 1}, so r² ≡ 0 mod 3 needs all three entries
nonzero: the 8 vectors (±1, ±1, ±1). The phases exp(2πi r₁/3) give 4ω + 4ω² = −4. The prediction is
χ₋₁(3) · 3 − 1 = −3 − 1 = −4.

**P5 holds.** The same object in two and four dimensions:

| n | rank of Q | local factor at p ∤ 2m | character | cases |
|---|---|---|---|---|
| 2 | 4 | (1 − X)(1 − χ₋₄(p) X) | fixed, Q(i) | 40 of 40 |
| 3 | 5 | (1 − X)(1 + χ₋ₘ(p) p X) | moves with the shell, Q(√−m) | 44 of 44 |
| 4 | 6 | (1 − X)(1 − p X) | trivial | 56 of 56 |

In even rank the character is that of the form, (−1)^((n+2)/2) times its discriminant: Q(i) for the plane, Q for four
dimensions. These are the L-functions ζ(s)L(s, χ₋₄) of the checkerboard and ζ(s)ζ(s − 1) of rock salt in four
dimensions (row 24). In odd rank there is no character of the form, and the character comes from the norm of k. This is
the reason, in conformal terms, that three dimensions has one field per shell and no single L-function.

**The constant term** (k = 0) has c(p) = p² − 1 and c(p²) = p²(p + 2)(p − 1) (p = 3, 5, 7); c(3³) = 792, c(3⁴) = 7614.
Its closed form, the scattering term of the series, is a next target.

## 2. The Lift at s = 2 (P6)

At s = 2 the coefficient holds L(1, χ₋ₘ), and the Bessel function of the coefficient is K_{1/2}, so the term at k is a
multiple of D_k(2) e^(−2π|k|t) / t. Computed exactly from the local factors and the class number of Q(√−m):

  D_k(2) |k| π³ / r₃(k²) = 2 for m ≢ 3 mod 8 and 6 for m ≡ 3 mod 8,   22 of 22 primitive k with m ≤ 40,

squarefree or not (m = 9, 18 included). For k with content d > 1 the ratio carries a further factor at the primes of d
(10 for d = 2 at m = 4, 8, 20, 24, 40; 26 for d = 4; 3.2 for d = 3 at m = 9), the Hecke structure of an Eisenstein
coefficient, not fitted. So E(Y, 2) is a lift of θ³ to H⁴: its primitive Fourier coefficients are the numbers of states of
the shells. The constants of Madelung and Hasimoto are not among them: summed over k, the coefficients give
Σ r₃(N)² N^(−w), the Rankin–Selberg series of θ³, and not Σ r₃(N) N^(−w). P3 holds.

## 3. The Values from the Shell Data and the Mirror (P4)

**The numbers of states, from Frobenius only.** For squarefree m, r₃(m) = c₂(m) · (2h/w)√(m/|D|) · (1 − χ_D(2)/2),
with h the class number of Q(√−m) as the finite sum h = −(w/2|D|) Σ a χ_D(a), and c₂ = 24, 16, 0 as in round 2. Then
r₃(mn²) = r₃(m) a(n) along squares. The generated numbers agree with a separate direct count for 150 of 150 N.

**The mirror.** The Gaussian weight is linear in the conformal point: exp(−πt x²) = exp(2πt X·O). The inversion rotor,
acting on densities of weight 3/2, sends r^(−2s) to r^(−2(3/2 − s)), but it does not preserve the ions. The mirror of the
sum over the ions is the dual group of the characters (Poisson summation): θ(t) = t^(−3/2) θ(1/t) for Z³, and for the
alternating sign the translation rotor by h = ½(1, 1, 1) gives θ₊₋(t) = t^(−3/2) θ_h(1/t), with θ_h the sum over
Z³ + h, whose squared lengths are N/4 with N ≡ 3 mod 8. Splitting the Mellin integral at t = λ gives a sum of
incomplete Γ functions over the generated r₃(N), N ≤ 400.

| Constant | Computed (λ = 1 and λ = 0.7 agree to 32 digits) | Published | Kind |
|---|---|---|---|
| rock salt M = −S(½) | 1.7475645946331821906362120355444 | 1.747565 (Wikipedia, "Madelung constant"); round 2's group sum to 25 digits | (c) value at s = ½ = the electrostatic energy per ion pair in units e²/d |
| Hasimoto ξ = −Z(½) | 2.8372974794806194766659171046077 | 2.837297; Hasimoto, J. Fluid Mech. 5 (1959) 317, drag coefficient ξ(3/4π)^(1/3) = 1.7601 (computed 1.76012) | (c) value at s = ½ = the first correction to the drag on a sphere |
| caesium chloride (test) | 1.7626747730709883979356733206386 | 1.762675 | (c) |
| plane checkerboard (test) | −1.6155426267128247238679233327586 | 4(√2 − 1)ζ(½)L(½, χ₋₄), by mpmath: the same 32 digits | (c) |

The inner sum of round 2 follows: D_e(½) = 2M/ln 2 = 5.042405548620847085, now computed and not read back. Zinc
blende follows from rock salt and caesium chloride by the relation of round 2.

**Where CGA entered, and where it did not.** CGA gave the object of sections 1 and 2, the conformal Eisenstein series
whose coefficients are the shells, and the translation rotor by h that carries the sign of rock salt to the coset. It did
not give the mirror of the lattice sum: the inversion rotor gives s ↦ 3/2 − s on each power only, and the mirror of the
sum came from Poisson summation over the characters. That is the same open link as in row 4.

## Verdicts

| Row | Extension | L-function | Known result | Match | Verdict |
|---|---|---|---|---|---|
| 6 rock salt | Q(√−m) per shell, as the Fourier coefficient at k of the Eisenstein series of O(Q, Z) | L(s − 1, χ₋ₘ)/(ζ(s)ζ(2s − 2)) at k; the sum is the Mellin transform of θ³ | 1.7475645946 | 32 digits, from class numbers and the mirror | partly: the mirror is Poisson, not a conformal rotor |
| 8 Hasimoto | the same | the same | 2.837297; 1.7601 | 32 digits; 1.76012 | partly: the same link |
| CsCl (test) | the same, with the coset Z³ + h | the same | 1.762675 | 32 digits | partly |
| plane checkerboard (test) | Q(i), fixed by the rank-4 form | ζ(s)L(s, χ₋₄) | 4(√2 − 1)ζ(½)L(½, χ₋₄) | 32 digits | reproduced |

By the README's rule (extension and L-function from the characters, a known value matched, no step open) rows 6 and 8
come close and do not move: the value is now computed from the shells' L-functions, which closes the open step of the
README, but the step from the shells to the value uses Poisson summation, the same link that keeps row 4 under test.
If the user counts Poisson summation over the characters as part of the Fourier step of the chain, both rows pass.

## What Failed

- P6 as written ("for every k") fails for k with content d > 1: the ratio carries a further factor at the primes of d.
  It holds for 22 of 22 primitive k.
- The constant term of the conformal Eisenstein series was not put in closed form.
- The conformal inversion does not supply the mirror of the lattice sum.
