# What we tried with prime counting, and what happened

For process of elimination. Each row: the idea, how it was computed, the result. Details and numbers are
in NOTES.md; scripts are in this folder. Status as of 6 December 2026.

How the computations work:

- **Counts.** `meshga.py` puts a multivector on the cells of a mesh, imposes flux conservation on the mesh and
  its dual, and counts the patterns (step factors x_i modulo p) that carry a solution. The fast count uses
  the one equation the constraint reduces to; it is checked against the full field count.
- **L-functions.** The counts at each prime give the coefficients; PARI builds the L-function and checks its
  functional equation.
- **Values.** An L-value is compared with the same quantity computed directly on the mesh, with no primes
  (Bessel integrals for the infinite mesh, or a sum over a large finite mesh). A match means 25 or more digits.
- **References.** `references.py` and `compare.py` (41 checks): Z0, Onsager, exact 2D gauge plaquettes,
  LoopTools B0.

## Worked

| Idea | How | Result |
|---|---|---|
| Line, free field | counts mod p, Dirichlet L-function, value at s = 1 | free energy 0.9624; partial products converge |
| Plane, free field, any mass | counts give an elliptic curve; L(2) | free energy, e.g. (45/2 pi^2) L(2) at c = 5 |
| Plane, single-propagator loop, any mass | L(1) of the curve twisted by -4 | matches at c = 5..10, times 1/2, 1/4 or 1/8 (fitted, not predicted) |
| Plane, loop with two propagators, zero outside momentum | difference of two single loops | matches the direct sum to 15 digits |
| 2D Ising | reduces to the plane | matches Onsager, including at the transition |
| 4D, massless | counts give a weight-4 form f | free energy and Z0 = (3/pi^2) L(f,2) to 30+ digits; Z0 closed form looks new |
| Plane at the quarter-turn mass c = 4 sqrt 2 | counts = lambda + lambda-bar for prime multivectors lambda | free energy 16 L(E64,2)/pi^2; probably known (Rodriguez-Villegas) |
| Massless plane as a sum over tilted grids | sum over a + b e12 | gives its L-function (classical) |

## Structure but no physical value

| Idea | How | Result |
|---|---|---|
| W, Z, Higgs (4D, mass) | counts, degree-4 L-functions | functional equations hold; conductors 480480, 672945, 5040 |
| Their values against loops | PSLQ of free energy and single loop against L-values | no match, for any combination tried |
| Each prime as a turn | eigenvalues of each prime's factor | true 4D turns; do not split into two plane turns or into left and right turns |

## Failed

| Idea | How | Why it failed |
|---|---|---|
| Refinement gives physics for interacting models (3D Ising, three-value model) | digit rule under refinement; quotient tests on series | gives only the last digits of huge counts; works only if the solution is already known |
| Cell types match values of s (s = 1 edges, s = 2 faces) | plane, multivector field cell by cell | no; s = top goes with the free energy, the centre with the single loop |
| Tilted grids give the counts | products over tilted grids | only for the massless plane; tilted grids do not depend on the mass |
| Counting modulo a multivector by multiplying the field | quotient of the field by q | not a valid operation (does not commute with the constraint) |
| Tilted refinement acting on patterns | (x, y) -> (x^a y^-b, x^b y^a) | scrambles solutions; raising to p respects addition mod p, a tilt does not |
| Mass as a hidden looping direction | conductors for m^2 = 1..12 | loop masses 1..4 are not simpler |
| Mass as a tie to the dual (triangular mesh) | determinants of both versions | only moves the constant; same kind of equation (on the square mesh it does give a new equation, not followed up) |
| Mass as the coupling between mesh and dual, partner version | meshga DualPair, DualPairN | exactly the plain massive field in 2D to 5D, with or without time (worked, see NOTES) |
| Mass as the coupling, neighbour version (half a diagonal) | meshga DualPair | plain averaging gives the quarter-turn curve (counts from prime multivectors); free energy matches no L-value combination |
| Mass written with the volume element (plane, m = 1) | meshga counts; free energy against L-values | counts are clean (conductor-42 curve plus the line's character), free energy matches no L-value combination |
| Neighbour coupling in 4D (averaged over 16 dual neighbours) | meshga NeighbourPairN; counts split into pieces | no quarter-turn pattern; other strengths not scanned |
| A 4D mass with simple counts | scan whole M = 9..80 and M^2 = 1..1599 | none; the 4D scalar equation does not carry the mesh's turns |

## Placement and the electron (6 December 2026)

| Idea | How | Result |
|---|---|---|
| Gauge turns in the interior sum only, or the boundary sum only | `placement2d.py`, `placement4d.py`: same flux, different turns | failed: counts change with the choice of turns |
| Gauge turns on edges, used in both sums | same | worked in 2D and 4D: counts depend only on the flux; unchanged under mesh <-> dual |
| Plane, half flux, mass on vertices | counts, curve u + v = (4 + m^2)^2 - 8, L(2) | worked: law for p up to 59; free energy = rational x N L(2)/pi^2 at m = 0, 1, 2 (probably in Boyd's tables) |
| Plane, half flux, mass on faces (volume element) | exact determinants, counts | clean law at m = 1 (u + v = 25/4, conductor 1230); free energy matches no simple multiple |
| 4D, half flux in one or two planes, all cells, mass on vertices | reduced equation against field counts; pieces of the counts | equation found, (m^2 + 8 - u2 - u3)^2 = 8 + U0 + U1 (flux plane tied to free plane by one number); no law found for the counts |
| Hestenes electron, even psi, right factors applied at the same site | `electron4d.py` | failed: does not give the mass relation |
| Right multiplication as a half-step slide | `slides.py`, symbolic | worked: slides commute with nabla, anticommute, square to one step |
| Hestenes electron, even psi, with slides (no charge) | `slides.py`; note `docs/lfunction/hestenes_mesh.tex` | mass relation with a leftover factor x1 x2 / x0 on m^2 (the two sides fetch psi from different places) |

| Mass term as one trivector, nabla psi = m psi T, values at cell centres | `trivector_mass.py` | worked: nabla psi = k psi, right multiplication exact, constraint = plain mass relation |
| Counts for k psi = m psi T, split by square/non-square signs | `trivector_count.py`, `trivector_law.py` | partial: pieces with 2, 3, 4 signed directions follow rules (p, elliptic curves); the plain massive count and the one-sign piece have no rule |

Ideas raised and not run: the gauge field in k psi = m psi T (a spin-plane rotation on the right); both numbers
per prime with the field off and on; massive 4D L-values against cross-products of two mesh quantities;
counting modulo a rotor; Hestenes' electroweak form (right multiplications as the gauge group, no mass to start).

## QED against an Euler product (12 and 13 December 2026)

The question: expand Z/Z0 in powers of the charge e, expand a product over primes of 1/(1 - p^-s), choose s, and
balance the two. Z is the sum over all the ways electrons and photons can move and meet; Z0 is the same with the
charge switched off.

**Outcome (13 December): set aside.** s is arithmetic: one number, the same at every prime, which picks where the
function is read. The geometry (mass, A, directions) goes into the constraint and so into the counts. The note
`qed_primes.tex` and the scripts `qed_primes.py`, `qed_balance.py`, `qed_vector_s.py` were removed; the committed
versions are in the git history (last at b050746). The checks for rows E to K were scratch runs, never committed.

Left sides used:

- Heavy electron on the 4D mesh (our sums): (1/V) log Z/Z0 = -24 k^4 e^2 + 3 k^4 e^4 - (1/4) k^4 e^6, then k^6 terms
  (-1152, +236.1, -32.3), with k = 1/(2(m + 4)).
- Hot gas of electrons and photons (literature, per V T^3): 11 pi^2/180 - (5/288) e^2 + e^3/(36 sqrt3 pi), then e^4 and
  e^5 terms (Arnold and Zhai 1994; Parwani 1994).

| # | Where s and the primes were put | How | Result |
|---|---|---|---|
| 1 | Primes are closed paths on the mesh; each path has its own s (number part from length and corners, angle from the charge) | `qed_primes.py`, `qed_e2.py`, `qed_balance.py` | exact for the electron's determinant, e^2 term matches the direct expansion. Set aside: the paths are an imported picture, not the ordinary primes |
| 2 | Ordinary primes; the whole charge series put into the prime 2; charge in the number part, s = s0 + c e^2 | algebra, in the note | balances the leading (k^4) term at every order, c ln 2 = 1/4. A fit: nothing left to test |
| 3 | Same, charge in a fixed plane part, s = s0 + (plane) e | algebra | fits e^2 and e^4, gives 0.15 k^4 at e^6 against 0.25 k^4. Failed |
| 4 | Same, plane part with an averaged angle | algebra | equal to row 2 |
| 5 | The prime 3 for the k^6 terms, same s as the prime 2 | algebra | power of k comes out 6.34, not 6. Failed for one s shared by 2 and 3 |
| 6 | One prime for each connected term: e^2 D1 with 2^-s, e^4 D2 with 3^-s, e^6 D3 with 5^-s; products fill in 4, 6, 8, ... | stated, not run with values | open |
| 7 | Reading the hot-gas numbers as sums over whole numbers | identities, 25 digits | e^0 is a sum of 1/n^4; e^2 is a product of two sums of 1/n^2; the electron changes only the factor at 2; e^4 holds derivatives in s at two values of s |
| A | p^-s = (k - eA)/m, with k and A as STA vectors, in one factor | `qed_vector_s.py` A | true term by term: 1/(1 - p^-s) is the electron line with 0, 1, 2 photons attached; p^-2s is a number part plus e times a plane part made of the differences of A; odd powers have no number part. But one factor is already the whole electron side, so the primes have no part and there is nothing to fit |
| B | One constant multivector s = sigma + v for all primes | `qed_vector_s.py` B | n^-s splits in two: n^-(sigma + \|v\|) on (1 + v^)/2 and n^-(sigma - \|v\|) on (1 - v^)/2 when v^2 > 0; a complex power when v^2 < 0. One electron line has the same two-piece form. Ruled out as the whole answer: every term commutes and points along v, and the terms of Z/Z0 need vectors in different directions |
| C | s = 1 + D/mu, where D = m - (k - eA) is the electron's operator (the electron line is 1/D) and mu is a large scale | `qed_vector_s.py` C | the sum of n^-s is mu/D + 0.5772 + terms that shrink as mu grows: the electron line with all its photons is the pole of the sum at s = 1. The product over ordinary primes converges to it. p^-s = (1/p) exp(-ln p D/mu), one step of size ln p, with every grade present. Open: closing the line and averaging over the photon |
| D | The vector in the label instead of in s: in a periodic box the momentum is a whole-number vector n; electron line n^-1 (a vector), photon line n^-2 (a number) | `qed_vector_s.py` D | each term of the e^2 sum reduces to squares alone, because k.p = (k^2 + p^2 - (p - k)^2)/2; so the e^2 term is a product of two single sums, and gives -5/288. The e^3 term is the n = 0 term of the photon's sum, 0.0051049. Open: the e^4 term |

Pairs of primes (13 December). Set-up: v_p = p^-s is a vector with v_p^2 = p^(-2 sigma); the factor at p is
E_p = (1 + v_p)/(1 - v_p^2); L = 1 + (terms with one prime) + (terms with two primes) + ... Reference: in continuous
space the one-photon term is exactly -6 A^2 in four dimensions, A the same integral for one electron. Test: scalar part
of the two-prime sum against -6 times the square of the scalar part of the one-prime sum.

| # | Choice of sigma and directions | Result |
|---|---|---|
| E | sigma = 1/2, bivector part of s the x-y plane at every prime (so every v_p along g0) | s = 1/2 - (pi / 2 ln p) g1g2 (1 - g0); L splits into zeta(sigma) on (1 + g0)/2 and zeta(2 sigma)/zeta(sigma) on (1 - g0)/2. Ratio depends on the largest prime kept (1.3, 11, 211 for primes to 10, 10^3, 10^5). Not -6 |
| F | Grade: L must be a scalar; v_p and -v_p together at each prime | factor 1/(1 - v_p^2), L = zeta(2 sigma). Ratio is positive for every sigma (0.40 at 0.6, 0.08 at 3). Ruled out |
| G | Grade: one vector per prime, vector parts summing to zero over the primes | ratio = -6 at sigma = 1.966. A fit, nothing left to test. The vector at p = 2 (0.274) is longer than all the others together (0.215), so they cannot sum to zero unless squares of both signs are allowed. The bivector part and the vector part at second order were not imposed |

Primes 2 and 3 with one shared s (13 December). The line with any number of A's is exactly two-sided:
R = sqrt(G), Y = -e R (A/m) R, G A G = R Y R, G A G A G = R Y^2 R, whole line = R (1 - Y)^-1 R (checked to 1e-15).

| # | Choice | Result |
|---|---|---|
| H | 2^-s = Y, the same s at every prime | 4^-s = Y^2 and 8^-s = Y^3 are the terms with A twice and three times. 3^-s = Y^1.585 carries the charge to the power 1.585, 6^-s to 2.585, 9^-s to 3.170: not terms of the expansion. Ruled out: whatever sits in a shared s appears at n to the power log n, so charge and A cannot be in s. They go in the coefficient a_p |

A geometric s, last tries (13 December):

| # | What was put in s | Result |
|---|---|---|
| I | The generator of a step, from the electron's equation: p^-s = exp(-s ln p), s where the generator sits, ln p the size of the step | a.nabla psi = (m a psi t + e a A psi) P^-1 - (a ^ nabla) psi for any step direction a (t the time direction, P the spin plane); checked on a wave in a constant field. On a wave s = (a.k) P, with no number part. The direction a is a choice the equation does not need, and there was no value to test against |
| J | The angle of the count: s_p = 1/2 - (theta_p / ln p) P, cos theta_p = a_p / (2 p^(3/2)), 4D field without mass | equal to the plain factor at every prime below 2 x 10^6, and (3/pi^2) L(2) = 0.15493339023106 = the closed-path sum. But it is only the coefficient a_p moved into the exponent: s_p differs at every prime, so it is not one s. The bare product of the factors wanders between 0.33 and 0.36 for primes up to 2 x 10^6, against L(2) = 0.5097 |
| K | One multivector s shared by all primes | sum of n^-s done directly: 3 + 0.7 P (P^2 = -1) gives zeta(3 + 0.7 i); 3 + t (t^2 = +1) gives zeta(4) on one half and zeta(2) on the other; 3 + N (N^2 = 0) gives zeta(3) + zeta'(3) N. Always the ordinary function at ordinary numbers, because everything built from one s commutes |

What the whole line came to:

- **A shared s cannot hold e or A** (row H), and a multivector s adds nothing a complex one lacks (rows B, K).
- **A different s at each prime is a rewriting** of the coefficient (row J). The turn at each prime is real and is
  fixed by the count; it belongs in the coefficient.
- **Arithmetic and geometry were being mixed.** The i of a complex s, and of the angle at a prime, is not known to
  be a plane of spacetime. Writing it as the spin plane was a conflation.
- **Gauge symmetry.** A on an edge is not real; only its turn round a closed path is. So A itself cannot sit in s.
  The gauge turns have a count of their own modulo p: p - 1 or p + 1 according to whether x^2 + 1 = 0 has a
  solution (4, 4, 8, 12, 12 for p = 3, 5, 7, 11, 13).

Notes on the rows:

- **B, what it leaves.** s has to hold the operators k and A themselves (row C), or differ from prime to prime, or the
  vectors have to sit in the labels (row D).
- **C, limits seen so far.** Each step exp(-ln p D/mu) is as hard to compute as the line itself. In the free results
  above the free energy is an L-value; here it would be the log of a product, a different form. On paper, once the
  momentum sums are done the weights hold ln n1 ln n2 + ..., which does not split over primes (not computed).
  Literature: zeta as a partition function with energies ln p is known (arithmetic gas); the operator placed in s
  was not found in one search.
- **D, what else was checked.** A photon line multiplies what sits between its ends by 4, -2, 0, 2, -4 for grades
  0 to 4. A whole number N has vector square roots, the whole-number vectors with n^2 = N; in 4D there are 8(p + 1)
  for an odd prime (classical). Their counts are the coefficients of zeta(s) zeta(s - 1), so each prime carries two
  values of s, one apart: the form of row B with a vector part of length 1/2. Whether the direction of that vector
  means anything is not tested.

Not tried yet: row 6 with real values; a direction for each prime (a vector square root of p in place of p); the
e^4 term in row D (a sum over three whole-number vectors); in row C, the number part of the step of size ln p
against a count modulo p; a product whose prime sizes are p, p^2, p^3 (counting modulo one fixed prime).

## What "mod p" has meant, and how each meaning fared

| Meaning | Status |
|---|---|
| Keep the step factors x_i modulo an ordinary prime p (the quotient mesh with p sites per direction); refinement is x -> x^p | works in every dimension: counts are well defined and make clean L-functions |
| Modulo a prime multivector a + b e12 as a tilted sub-mesh | counts come out this way only at special masses (massless plane, quarter-turn mass) |
| A tilted refinement as a map on solutions | failed: only x -> x^p respects addition |
| Modulo a multivector by multiplying the field on the right | invalid as first built (does not commute with the constraint); not retried with slides |
| Each prime as a turn (the angles of its factor in the L-function) | measured: one angle per prime in the plane, two in 4D with mass; the 4D turns do not split into plane turns |

## The Mass Gap Read From the Top Value of the Action (19 December 2026)

- The guess: nothing holds a gauge field of SU(2) or SU(3) at the top value M = 2n of its equation, as the constant
  wave holds a free field there. It fails in the reading by equation. On a closed surface of F faces the top value
  M = 2F is the massless point of the mesh of the surface, and the fields with every face equal to 1 reach it, for
  the circle group and for SU(2) alike (`gluon_surface.py`, 540 of 540 values of M for the formula behind this).
- What this rules out: reading the gap from a level of the action on one closed surface. Not ruled out: an edge
  shared by three or more faces, and the reading by states.

## The Formula for SL(3) With Both Traces (19 December 2026)

- The formula of mesh, wall and centre terms was written for SL(3, Z/p) from the characters of the group. With the
  equation in tr U + tr U⁻¹ it fails: 0 of 80 values of M for three discs, and for a closed surface 8 of 10 at 4
  faces and 1 of 10 at 5 faces (`gluon_junction_su3.py`). The statement for closed surfaces of SL(3) had been
  tested at 2 and 3 faces only, where it holds.
- The cause: tr U + tr U⁻¹ + 2 = (1 + X)(1 + Y)(1 + Z), so every element with an eigenvalue −1 has the value −2.
- What stands: the same formula with tr U alone, at 80 of 80 values of M, and the count itself for both equations.

## The Constant of the Three-Face Mesh of SU(3) as a Value of Its Card (19 December 2026)

- The return sum of the mesh at its top value M = 9, W = 1.09218191353319949848, was compared with the values at
  s = 1 and s = 2 of the two forms of level 27 and weight 4 (`su3_three_faces.py`). No whole-number relation with
  coefficients up to 10⁶ was found, with or without √3.
- The card at the top value, 27.4.a.a, has a zero at the centre, so the reading Z0 = 3 L(f, 2)/π² of the free 4D
  mesh has no direct counterpart here.
- What stands: the family and both special cards, at 4092 of 4092 and 44 of 44. The quasi-periods of the card are
  not yet in the search.

## The Constant of the Three-Face Mesh With the Usual Action (19 December 2026)

- The return sum at the top value M = 18, W = 1.12556477225308312309, was compared with L(114.4.a.d, 1)/π
  (`su3_three_faces_action.py`). No whole-number relation with coefficients up to 10⁸ was found, with or without
  the square roots of the divisors of 114. The card has a zero at the centre, as 27.4.a.a does for tr U alone.
- The count at the special values is matched to its card modulo p only. The exact count has a further term, p
  times a whole number of size √p, and the curves behind it are not identified.
- The derivative at the centre was added to the search for both constants, in a check outside the scripts:
  L′(2)/π² of 27.4.a.a for tr U alone and of 114.4.a.d for the usual action. No relation was found, with
  coefficients up to 10⁵.
- What stands: the recurrence of the walk series, the four special values, and one form for each among 4020.

## The Zero at the Centre as the Reason the Return Sum Has No Name (19 December 2026)

- The guess: the return sum at the top value is a value of the card when the card has no zero at the centre, and
  has no name when it has one. It fits the two gluon surfaces of three faces (zero, no name) and the free 4D mesh
  (no zero, Z0 = 3 L(2)/π²).
- The test on the fourteen hypergeometric families (`top_value_numbers.py families`): eight have a zero at the
  centre. Of the six without one, the return sum is a rational multiple of L(2)/π² in 1 of 6. The guess fails.
- What stands: three of the four numbers at the top value are tied to the card in both gluon families, and the
  return sum is the one that is free.

## The Integral Over the Group as One of the Four Numbers (19 December 2026)

- The guess: the weight of the group on each face replaces the unnamed return sum W by the named numbers at the
  top value, the value L(1) of the card and its period.
- The test (`group_integral.py`): the integral over the group at the top value, to 140 digits for tr U alone
  and 125 digits for the usual action, searched against 1, Y0, Y1, Y2, Y3, π²Y0, π²Y1, π² and 1/π² with
  coefficients to 10⁴. No relation in either family, 0 of 2.
- What stands: for tr U alone the integral is a rational combination of 1, W, 1/π² and two further sums of the
  walk series. For the usual action its equation has degree 6 where the walks have degree 4.

## The Recurrence of the Mesh of Five Eigenvalues From Its Walk Numbers (19 December 2026)

- The aim: the family of the three-face surface for the group of the Standard Model, as a recurrence of the closed
  walks on the mesh of 3 rows and 5 columns, the way the family of SU(3) was found.
- The test (`standard_model_surface.py family`): walk numbers modulo 2³¹ − 1. With 900 of them no recurrence of
  degree 4 to 19, and with 2600 none of degree 16, 20, 24, 28, 32, 36, 40 or 48, up to 2516 unknowns. The same
  search finds the meshes of 2, 3 and 4 columns at 12, 55 and 304 unknowns.
- What stands: the walk numbers, the count formula, and the special values read from the critical points. The
  walk numbers cost time as the fourth power of their number, so the recurrence is to be found another way.

## A Separate Term From the Six Elements in the Count (19 December 2026)

- The guess: the count on a closed surface for the group of the Standard Model has a term of its own from the six
  elements that the group divides out, as the count where three surfaces meet has a term from the centre.
- The test (`standard_model_surface.py`): the count is p⁸ times the six forms of the mesh plus a constant, at 24
  of 24 values of M, with no further term. The integral over the group is the same with and without the six.
- What stands: the six show in the special values 30, 14, 3 and −13 and in the count sorted by the determinants
  modulo sixth powers. A triple of faces at 1, ω and ω² times 1 is not a critical point of this mesh, although it
  is one for SU(3) alone.

## The Partner of the Card as the Name of the Return Sum (19 December 2026)

- The guess: the return sum at the top value of a gluon surface, the one number the card leaves free, is a number
  of the partner of the card, as Z1 on the 4D mesh is a number of the partner of 6.4.a.a.
- The test (`top_value_numbers.py scan`): the return sum against the periods of the card and of its quadratic
  twists. None for 27.4.a.a and none for 114.4.a.d, 16416 trials each, and 1 of 14 for the hypergeometric
  families. The partners at levels 27 and 114 were not built.
- The literature on the hypergeometric families, which include the family of tr U alone: the partner names two
  other numbers at the special point, and the return sum belongs to a third object.
- What stands: the return sum is named by the card in two cases, 6.4.a.a and 8.4.a.a. Elsewhere it needs the
  integral of the form of the card between two points inside the upper half-plane.

## A Card at Every Special Value of a Mixed Cell (20 December 2026)

- The expectation: every cell of weight 4 carries a form of weight 4 at each sum of critical values of its blocks,
  as the 4D mesh and the gluon surface do.
- The scan (`cell_generator.py`): for the 8 cells that mix two kinds of block, a card at 0 of 35 special values
  reached in one way. The same cells have a recurrence of degree 6 and not 4.
- What stands: a card at 2 of 2 special values reached in two ways (5.4.a.a for K² F3 at M = 2, 6.4.a.a for K R4
  at M = 2), and at 38 of 39 special values of the 11 cells of degree 4.
- Not done: the six numbers per prime of a mixed cell were not identified.

## A Card Value for the Return Sum at an Edge (20 December 2026)

- The expectation: at a special value the return sum of a cell is a value of the card found there, as Z0 is at the
  top value of the 4D mesh.
- The scan (`return_sum_scan.py`): at the 18 edges of the 11 cells of weight 4 and degree 4, a value of the card
  at 3, and the 3 are one number, Z0, at M = 8 and −8 of K⁴ and at M = 16 of Q R4. Each number was tried against
  L(1), L(2) and two periods of its card, with a factor of a fraction, the root of a squarefree number below 1000
  and a power of π.
- What stands: at the 20 interior special values a part of the return sum is a value of the card at 20 of 20.
- The reason, from `node_rule.py`: the 15 edges without a name are the 15 edges whose card, twisted by the
  character of the node, has rank 1. The 3 with a name have rank 0.

## L(card, 2) as the Test for a Name (20 December 2026)

- The idea (user): the end of the stretch of a system is a point of a group attached to the card, the return sum
  has a name exactly when the point has finite order, and infinite order goes with L(card, 2) = 0.
- The tally over the 39 points of `return_sum_scan.py`: the rule 'a name exactly when L(card, 2) is not zero'
  holds at 27 of 39. Five points have L(card, 2) ≠ 0 and no name, all edges: K³ Q at −6, Q F4 at −8, Q f4 at −4,
  R5 at 25 and f5 at 5. Seven have L(card, 2) = 0 and a name, all interior: K³ Q at −2, Q F4 at 0, F3² at 3 and
  −5, F5 at 2 and −6, S33 at 0.
- What stands: at the edges L(card, 2) = 0 goes with no name at 10 of 10.
- The setup that failed was the card without a twist. With the card twisted by the character of the node the
  rule holds at 29 of 29 (`node_rule.py`), and the idea of finite order stands.
- On the 14 hypergeometric families (`hypergeometric_test.py`) the card without a twist predicts 6 named top
  values and 1 is named: 9 of 14. With the twist the rule holds at 14 of 14.

## A Card Value for the Banana Diagram at Every Special Value (20 December 2026)

- The expectation: the four-loop banana diagram, which is the cell R5 integrated over the positive part of the
  torus, is a value of the card at each special value, as it is at t = 1.
- The test (`banana_r5.py`): the diagram to 44 digits at t = 1, 9, −7 and 25, against the values of the card,
  whole-number combinations with π² L(2) and π³ L(1), the root of the character, ζ(3) terms and the torus period.
  A closed form at 1 of 4: (π²/2) L(6.4.a.a, 2) at t = 1.
- What stands: the torus period follows the node rule at all four points. The diagram is a second number, with one
  more piece from the right-hand side of its equation, and that piece was not computed.

## A Card for the Stacked Triangular Net at Five Special Values (20 December 2026)

The cell K F3 has special values −5, −4, −1, 0, 4 and 8. The generator names the card at −1 alone (15.3.d.b).
`low_dimension_scan.py` looked for the other five in three ways, and each failed at 5 of 5.

- A form of weight 3 with a quadratic character, levels to 10⁶, with the count twisted by every quadratic
  character of discriminant up to 120.
- The square of a form of weight 2 with whole-number coefficients, levels to 10,000, with the same twists; a
  scratch run with the 96 discriminants up to 3000 built from the primes up to 13 gave the same result.
- The pattern of the symmetric square of any curve over Q: the count minus a constant, times a character, is a
  square a² with |a| ≤ 2√p at every prime. No constant from −40 to 40 and no character gives the pattern.

The same lookup found the card at K f3, M = 5: the symmetric square of the curve 6241.b twisted by −79. The piece
of K F3 is therefore not the square of a curve over Q. The return sums at the five values are recorded to 40
digits in `low_dimension_scan.json`.

## The Honeycomb Net With Two Strengths for the Width of Graphene (20 December 2026)

The two bands of graphene that touch at K were compared with the honeycomb net (`hopping_models.py`). The net
with one strength puts the saddles at ±t from the touching point, and the hopping model has them 2.29 eV below and
1.68 eV above. A second strength t′ between second neighbours fits both saddles (t = 1.983, t′ = 0.303 eV) and then
predicts the bottom of the lower band at −8.68 eV. The source calculation has −7.63 eV. The net with two strengths
fails for the width by 1.05 eV. The special points (touching at K, saddles at M) are those of the net.

The hopping model of graphene in the dataset is itself wrong at Γ by 1.30 eV against its source, so the test used
the energies of the source there.

## The Slope Formula at Rank 2, and a Rule for Its Fraction (20 December 2026)

The slope formula of `slope_formula.py` holds at the 12 hypergeometric families whose twisted card has rank 1. For
X12,2 the twisted card 864.4.a.a has rank 2, so its slope is zero. The same combination X of the four constants
was searched against the second derivative L″(864.4.a.a, 2) = 7.8798973914, 1, log 2, log 3 and log 5, with whole
numbers up to 10⁵ at 40 digits. No relation exists in that range. One number of the system does not carry a group
of rank 2.

A rule that gives the fraction r of the 12 families from the degree, the top value and the level of the twisted
card was looked for by hand and not found. The ratio of r to the level takes the values 5/6, 5/12, 9/2, 6, 2, 1,
1/4, 2, 1/4, 1/4, 1/4 and 3.

## An Elementary Rule for the Fraction of the Slope Formula (20 December 2026)

In units without a convention the fraction of the slope formula is c = −1/n at 17 of 18 systems, with n a product
of powers of 2, 3 and the primes of the levels (`slope_fractions.py`). A rule for n was looked for against the
degree κ, the level and the index of the level, by hand. It fails: n over the index is 2⁸ at four families and
2⁸ times 25, 3, 9/8, 8, 4, 27/2, 3/8 and 3/4 at the eight others, and two families with κ = 2 give 1 and 3/8. The
gluon surface has c = −5/n.

## A Card for the 4D Mesh With a Photon Value on One Plane (20 December 2026)

`flux_plane.py`. With q = -1, a cube root or a fourth root of 1 on one plane, the count at a special value was
matched against forms of weight 4 and trivial character: whole-number coefficients (all levels of the LMFDB),
coefficients in a field of degree 2 (levels to 6000), 3 and 4 (levels to 3000). Nothing fits at 0 of 10
whole-number special values and 0 of 12 special values with a square root. The plain mesh passes 3 of 3 in the same
run. The equation of the return sum has order 10 or less for q = -1 against 4 without q, so the count holds more
than one piece, and a single lookup cannot find them. `flux_pieces.py` then computed the numbers per prime directly: the count is one piece of 6 or 8 numbers
per prime (two of 4 at M = 0), which no table of forms of weight 4 can hold. Only M = 0 has a mirror that splits
the count; at the other special values the symmetries of the equation act by a sign and split nothing.

## The Force Group as the Group of the L-Function (20 December 2026)

`group_moments.py`. The guess was that the group of a family follows the force group of its system. The moments
of the numbers per prime over M give the full symplectic group of the size of the family at 10 of 10 systems: the
4D mesh with a photon value of order 2, 3 and 4, and cells that carry SU(2), SU(3), SU(4) and SU(5). The group
does not change with the force. In 13 of the 19 cells of four variables, the gluon surface among them, the count
mixes the main piece with larger pieces of lower dimension and this method does not isolate the group.

## A Formula for the Constants of the Mesh With q = -1 (20 December 2026)

`flux_constants.py`. The seven return sums of the 4D mesh with q = -1 on one plane, known to 45 digits or more,
were tested against the values at s = 1 and 2 of the 66 forms of weight 4 of level 2^a 3^b up to 200, and against
each other. A formula was found for 0 of 12 constants and a relation in 0 of 298 sets; the plain mesh gives 3 of
3 in the same run. The count at these special values is one piece of 6 or 8 numbers per prime, so a form with two
numbers per prime is the wrong kind of object.

## One Card for the Electron and Photon Counted Together (20 December 2026)

`joint_count.py`. The count of the plane system with a free photon value was matched against forms of weight 3
and squares of forms of weight 2 at 63 special values (c = 0, ±1, ±1/2, ±1/4, 2): 0 of 63. At c = 1 and 2 no
recurrence of the walk numbers was found within 201 terms with at most 14 shifts and order 14, and for the full
4D system none within 700 terms at c = 0.

## The Hopping Alone as the Equation of a Field With a Photon Value (20 December 2026)

`flux_plane.py`, `flux_pieces.py`, `flux_constants.py`, `joint_count.py`, `joint_4d.py`, `joint_rotor.py`. These
took the sum of the steps as the equation of a field in a photon or rotor field. The full mesh derivative has
one more term per plane, the amount by which the two steps fail to commute, between a basis k-vector and its
product with the bivector of the plane. For q = -1 it changes the equation from (M - u3 - u4)^2 = u1^2 + u2^2 to
u1^2 + u2^2 + 4 (`flux_full.py`). The six scripts describe a particle with charge and no spin. In the three joint
scripts the field's own term was joined by adding c (g + 1/g) to M, which was a guess and was not derived from the
mesh.

## The Face Gears as Free Units Modulo p (21 December 2026)

`gear_count.py`. The face-gear settings of one photon wavelength that admit a rotor solution were counted with the
two-site equation of `qed4d.py` and the electron's step factors free. Every setting admits one: 72,544 of 72,544
over ten primes, and at every rung of teeth the ten primes hold. The count is a point count on the characteristic
polynomial of the cell, which is the commuting part of the problem, and the existence question is empty there.

## The Mean of log P With a Gear of 2 Teeth Against the Flat Numbers (21 December 2026)

`mahler_check.py`. The mean of log P on the 4D mesh with 2 teeth on one plane, 3.912444341496657475455619561746806866899
at m = 0, has no whole-number relation with 1, ln 2, ln 3, the slopes of 6.4.a.a at 0 and −1, ζ(3)/π²,
L(6.4.a.a, 2)/π², Catalan/π and the slopes of 24.a and 15.a, in 4 searches (5, 7, 9 and 11 numbers, coefficients up
to 10⁵, 10⁴, 2000 and 500). The gear changes the variety, so the flat mesh's L-function is the wrong one to search
against. The variety of the gear, two square nets tied by t = W² − 8, has not been counted.

## The Mass Gap as a First Level That Survives the Ladder, With SL(3, Z/N) (21 December 2026)

`sl3_gap.py`. The guess: the first level stays above zero up the ladder for the gluons' group and falls for the
circle. With SL(3, Z/N) as SU(3) modulo N the level does stay up (as a mesh, on a loop, and on one and two faces
away from λ = 4), but for a reason that SU(3) does not share: the group has no elements near 1, every state costs
about 1, and a face is either spread over the group or flat. Where the two meet the gap closes as 1/√order (6 of
6 groups). The circle's level falls only because its step 2π/N shrinks. So this pair does not separate a massless
force from a gapped one. The setup that is ruled out is SL(3, Z/N) with costs that do not follow the distance
from 1; the idea of the ladder is not.

## A Static Curvature That Turns From Place to Place (23 December 2026)

`turning_curvature.py`. In a constant curvature B the lowest gluon wave of SU(2) has the energy squared B − 2B = −B. The
guess was that a curvature that turns in space and colour averages the negative part away. It does not: the lowest
number of −D·D − 2F is negative in 44 of 44 random static fields, from −0.12 B where the curvature turns quickly
(√B/q = 0.22) to about −B where √B/q is 1. By hand the nine waves with k = 0 have the mean (2/3 − 16/9)⟨a²⟩ = −(10/9)⟨a²⟩
in a weak field: D·D raises and D∧D lowers by more. The run gives −1.166 on 10 points a side and −1.121 on 14. The
setup ruled out is a static field with curvature in space alone. With equal curvature in the two planes of 4D, F = IF,
the constant field gives 2B − 2B = 0 by hand.

## The Gap From Separate Solutions F = IF and Their Mirrors (23 December 2026)

`self_dual_volume.py`, `two_solutions.py`, `mirror_pair.py`. The correlator of one solution falls as 1/x⁸, as for a
massless field. The guess was that two solutions act on each other as charges, 1/d², and that the two kinds screen each
other. The 1/d² term of the volume is a matter of labels (5 of 5 pairs), and the mirror pair acts as two dipoles, 1/d⁴
with mean 0 over the relative rotor. The setup ruled out is a thin gas of solutions. Solutions that overlap, at
sizes near L, are not covered.

## The Gap as the Minimum of k [1 + (12/11)/ln(kL)] (23 December 2026)

By hand. The curvature summed over all b gives nΛ/π², the bending of the vacuum's weight gives 2k/g², and the waves above k are put
into g. The formula has the minimum 5.13/L and does not depend on n. It fails relativity: √(E² − k²) L is 4.8, 10.8, 72.8, 584 at
kL = 1.88, 10, 100, 1000, where a mass gives one number. The curvature bound needs the bending at every field and was used at
A = 0 alone. The setup ruled out is any expansion of the gap in powers of g.

## The Size as a Function on a Closed Surface in f = L E₁ (23 December 2026)

By hand. The guess was that d log L is a rational form in f, so that its residues sum to 0. With a gap the corrections at large
size are exponentials, of the order exp(−(√3/2) mL) for one particle in a box (Lüscher, known). Every power of 1/f after df/f is
then absent, and a rational form with that property is df/f everywhere, without the pole at f = 0. The far end is an essential
singularity. The count −153/121 − 1 = −274/121 therefore says nothing about other poles. The setup ruled out is a finite list
of poles; in `step_times_size.py` the singular points are infinite in number, one for each wave.

## 1 − ζ of the Centre as the Reason for the Gap (24 December 2026)

By hand. The pair ab = ζ ba gives ab − ba = (ζ − 1) ba, with 2 for SU(2) and √−3 times a unit for SU(3). The gluon does not see the
centre, so for the gluon the pair commutes. The number measures the centre and not the curvature. G₂ has no centre and is expected to
have a gap. The setup ruled out is any cause of the gap taken from the centre or from Q(ω).

## Not tried yet

- Prime counting for interacting gauge fields (only Monte Carlo, as a check).
- Loops with outside momentum; electroweak diagrams beyond the zero-momentum loop.
- Two-loop integrals for QED by counting modulo primes (the direction from 13 December on).
- The user's guess (13 December): QED and the electroweak theory match some algebraic variety, and choices of s
  tell about gauge choices that relate families of solutions. One fact that fits: a piece of a count multiplied
  by p is the same function read at s - 1 (the "3 p times the curve" piece of the 4D count).

- The gap of the 4D field of SU(n) from the derivative on one coupling line, D = d + (N + tE) dt/t
  (`gap_two_ends.py`, `mass_lattice.py`), set against lattice simulations (`gap_lattice_targets.py`, 22 December
  2026). Its dependence on n, sin(π/n)/(π/n), rises where the measured gap falls: 0 of 8 values of n. Its masses
  without charge, 1 : √3 : 2 : √7 : 3, match 2 of the 7 lowest states of SU(3), and not the two lowest. The
  derivative on one coupling line does not describe the 4D gap.

- The number that the centre leaves in the sum of the derivative as a mark of SU(3) alone (`centre_character.py`,
  `centre_ladder.py`, 22 December 2026). The sum with the centre's power inside leaves a number that is new at
  each prime for SU(3), SU(4), SU(5) and SU(6) alike (37, 37, 17 and 37 primes, all passing). Only SU(2) leaves
  none. The mark separates SU(2) from the rest; it does not single out SU(3).

- The gap as the ratio of the mean of a wave over the group to its mean over the eigenvalues (`wave_leftover.py`,
  22 December 2026). The ratio is exactly 1/(p + 1) for SU(2) and 1/((p + 1)(p² + p + 1)) for SU(3) (148 of 148
  and 46 of 46 waves). It is a formula in p, it does not settle to a constant, and it is not the 6.51 and 6.28 of
  the simulations.

- The gap over the pole and the mass ratios of SU(3) by a search among the values of the forms of the leftovers
  (`leftover_values.py`, 22 December 2026). The values inside the strip of 6.5.b.a, 6.6.a.a and 3.6.a.a, with
  inverses, completed values, ratios, powers of π and small whole factors, were set against the gap over the pole
  at SU(3), SU(2) and large n and against seven mass ratios of SU(3). Found against chance: 53 against 41.1 among
  232 candidates, 518 against 527.1 among 4558, 5295 against 5202.3 among 46347. The matches are at the rate of
  chance. What is ruled out is the search: at an error of 3.5 percent it cannot single out a value. A candidate
  derived from the sum over the loops and named before the comparison is not ruled out.

- The gap over the pole and the ratio 2++/0++ from the square character of the level (`two_loop_character.py`,
  22 December 2026). Six candidates were named before the comparison: the new L-function V of degree 4 at s = 2
  and 3, the same over L(6.4.a.a) at the same s, and L(32.3.d.a) at s = 1 and 2, each with its inverse. Matches
  within two errors: 0 of 24. The nearest is L(V, 3)/L(f, 3) = 1.3704 against 1.437(11), at 6.1 errors. The setup
  ruled out is the square character of the level; the characters of order 3, 4 and 6 and a character of the
  eigenvalues are not ruled out.

- The running of SU(3) from the series of the dimensions of its characters at s = −1 (`closed_word_series.py`,
  22 December 2026). The series Z(s) = Σ_χ χ(1)^(−s) counts the closed words a b a⁻¹ b⁻¹ at s = 0, 2, 4, …, and for
  SU(2) it is ζ(s), with 4 ζ(−1) = −1/3, the second term of 11/3 = 4 − 1/3. The target was that the 4 and the 3 of
  the eight appear in the series of SU(3) at s = −1. Continued by a contour integral (3 of 3 checks at s = 1, 2,
  3), the series of SU(3) is 0 at s = −1, −2 and −3 and 1/3 at s = 0. The setup ruled out is the colour group's
  series read at s = −1. The spin group's series there, and a weight inside each closed word, are not ruled out.
- **The ladder 3, 9, 27 as the logarithm of the running** (`frobenius_ladder.py`, 23 December 2026). Frobenius
  multiplies the number of a generator by p and its norm by p². The target was a quantity that grows by a fixed
  amount at each step of Frobenius at 3, with the whole number 11. On the three, the eight and the six every
  norm grows by the factor 9 a step and every count settles (9 of 9 cases): powers and no logarithm. The sum of
  1/norm over all generators is a logarithm, with the coefficient L(1, χ₋₃) = 0.6046 and not 11. The setup ruled
  out is Frobenius repeated on one generator. A sum over the generators with a weight inside, and the field Q(i)
  of the volume element, are not ruled out.
- **The derivative's own class at each prime as the source of an L-function** (`derivative_product.py`, 23
  December 2026). The class at p from K(p) = Σ e((x + y + z)/p) over x y z = 1 is a turn of SU(3) at 9,592 of
  9,592 primes, and the product read by the three has no pole. The sum Σ a_n e^(−n/X) grows from 3.7 to 27.8
  over X from 125 to 4,000, as classes drawn at random do, where a true L-function of conductor 1 stays at 0.352.
  The setup ruled out is one strength of the wave read at every prime. The counts over all strengths, which are
  counts on one equation, are not ruled out: they gave the forms of level 6 and 3.
- **The label n modulo 3 of a wave tied by a cubic field, as a charge read in the conductor at 3**
  (`cubic_field_floor.py`, 23 December 2026). The guess, named before the run: n = 1 and 2 carry the charge of
  the centre, n = 3 is the first wave of the vacuum's kind, and the difference shows in the conductor at the
  prime 3. The conductor is 324 at n = 1 to 6 on the field of ∛2 (6 of 6). The label shows in the sign of the
  mirror symmetry instead, a cube root of 1 that is 1 where 3 divides n (12 of 12 waves on ∛2, ∛5, ∛6), and
  on ∛3 the sign is 1 at n = 1, 2, 3. The setup ruled out is the conductor as the reader of n modulo 3, and
  with ∛3 the sign as a rule that forces n = 3. The value 2π of frequency × mass at n = 3 has no rule behind
  it yet.
- **The waves of the pair tied by its unit, against the ratios of the lowest states of SU(3)**
  (`pair_unit_wave.py`, 23 December 2026). The rule, fixed before the comparison: the states are the waves at
  frequency × scale = 2πk, and a mass is the frequency. The second and third over the first are 2 and 3 (1.968
  and 2.943 with the mass as the root of D²), against 1.437(11) and 1.549(16) in the simulations: 0 of 2. The
  three waves are one wave and its overtones and carry no rotor label, where the measured states differ in
  spin and mirror. The setup ruled out is the ladder of one wave as the list of states. A wave that carries
  rotor labels (n₁, n₂) at the two sides, n₁ + 5 n₂ divisible by 12, is allowed by the field, and by hand the
  unit's angles −π/4 and 3π/4 put the frequency of the labels (2, 2) at frequency × scale = π; its mass has
  no definition yet.
- **The unit of the field of the 12th roots of 1 as the mechanism of the gap, tested on SU(2)**
  (`own_sum_powers.py`, 23 December 2026). The construction that gave SU(3) with 4D its unit was applied to
  SU(2). Joined prime by prime, the entry of SU(2) is p χ₋₄(p), rational, and the join stays in Q(i), which
  has no unit of infinite order. Joined by adding D², the sum is η(8z)⁹, not 0 at 2,500 of 2,500 terms, with
  no field. SU(2) gets no unit: 0 of 1. The setup ruled out is the unit as the reason every non-commuting
  group has a gap. The two joins are different operations (the sum of the lattices of labels and their
  product), and the unit needs the second where D's own sum for a product of groups is the first.
- **A mass for the geometric D from one field A** (`zero_wave.py`, 24 December 2026). D·D has a least value m² > 0 when the parts of a
  constant A share no eigenvector, but D² = D·D + F reaches 0 at a real wave for every constant A: 200 of 200 in the plane (proved
  in lean/Stretch.lean), 100 of 100 in space, 60 of 60 in 4D, and 6 of 6 periodic fields that vary in space. The cause is the winding
  of Σ eᵢkᵢ at large k. The setup ruled out is one field A acting on waves with all the grades; the vector part of D² and the sum over
  A are open.
- **A mass for the field's own waves around a fixed constant A** (`grade_zero.py`, 24 December 2026). The operator of small waves of the field holds
  the commutator twice and is below 0 at some real wave for every constant A with a commutator: 26 of 26 for SU(2), 84 of 84 random, 10 of 10
  for SU(3). Such an A is not at rest. The setup ruled out is A held fixed.
- **(√p − 1)² as the least −D·D in every dimension for d = 4** (`cauchy_condition.py`, 25 December 2026). The four elements (2 ± i ± j ± k)/√7 of
  SU(2) were predicted to keep |λ| ≤ 2√7 on every character but the trivial one. The bound holds in 60 of 60 odd dimensions and 56 of 60
  even ones, and fails in dimensions 2, 18, 92 and 108. A gap is still there, with least value 1.953 in place of 2.708. For d = 3 and p = 5
  the bound holds in 120 of 120. The setup ruled out is the bound on the even dimensions for these elements; the reason is open.

## Pattern so far

The method gives physical values when the counts make an L-function with two numbers per prime (line, plane,
4D massless). With four numbers per prime (4D with mass) it gives clean L-functions but no values yet; with charge in 4D, a clean equation but no law yet. It has
not yet produced a value for an interacting model. For the electron with a free photon value it gives the special
values, their field and three threshold strengths (`joint_count.py`).
