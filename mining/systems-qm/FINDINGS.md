# Rows 16 to 19: Quantum Mechanics

Rows 16, 17 and 18 are reproduced. Row 19 is reproduced for one particle and partly for the bands of nuclei.

One ingredient is common to the four rows. The action of the particle becomes the action of a wave by Planck's
rule, momentum = −iħ × derivative. This rule comes from outside the chain. After it, the energy operator is read from the
action, and no constant is fitted.

| Script | Content | Run Time |
|---|---|---|
| `rotor_ring.py` | rows 16 and 17, the chain and its L-functions | 10 s |
| `reference.py` | the targets by direct sums and integrals, set beside the chain; run second | 45 s |
| `hydrogen.py` | row 18 | 4 s |
| `oscillator.py` | row 19 | 5 s |
| `cl.py` | the geometric algebra used by the others | imported |

## Where Frobenius Acts

| Row | Labels | Extension of the labels | What Frobenius does |
|---|---|---|---|
| 16 | whole numbers k | Q | Nothing. With a constant A = 1/5 it exchanges √5 and −√5. |
| 17 | odd numbers m = 2j + 1 | Q | Nothing. At a turn of the molecule it acts through χ₋₄, χ₋₃ or χ₋₈. |
| 18 | n(1 + i) | Q | Nothing. Q(i) does no work. |
| 19 | N + 2 + ω | the energy uses N only: Q | Nothing on the energies. Q(ω) does no work in them. |

A wave on a commuting group is multiplied by p in its label when it is raised to the power p. The Euler product of
ζ over the labels comes from that map, and it does not need an extension. An extension appears when a
character is evaluated at a class of the group of finite order, where its value is built from roots of 1.

## Row 16: Particle on a Ring

| Step | Content |
|---|---|
| Action | ½ m v² on a ring of radius 1; for the wave, \|Dψ\|²/2m. |
| D | u ∂, with u the unit direction along the ring and u² = 1. On exp(ikθ), D² = −k². The energy is E = −D² = k² in units ħ²/2m. Limit: the constant wave has E = 0. |
| Characters | exp(ikθ), k a whole number, of the group of turns. |
| Extension | Q. |
| First match (a) | Levels k², one state at 0 and two at each other level. Exact. |
| L-function | The sum over k ≠ 0 of E⁻ˢ is 2 ζ(2s). |

Comparison (b), the partition function Z(t) = Σ exp(−k²t), without the wave k = 0. The integral is done on the direct
sum, and it is set against Γ(s) · 2ζ(2s).

| s | Integral of tˢ⁻¹ (Z − 1) | Agreement |
|---|---|---|
| 1 | 3.28986813369645287294483 | 26 digits |
| 2 | 2.164646467422276383032007 | 26 digits |
| 3 | 4.069372247937796558858072 | 26 digits |

Comparison (c), s = 1: the response of the ring at a point source, which is the second-order response of a level. The
equation −G″ = δ − 1/2π with mean 0 has the solution G = θ²/4π − θ/2 + π/6, so 2 Σ 1/k² = 2π G(0) = π²/3 and
ζ(2) = π²/6. The agreement is 30 digits.

**An extension that does work.** With a constant A = a, D = u(∂ + ia) and the levels are (k + a)². A gauge choice
multiplies the wave by a character and moves a by a whole number. At a = 1/5 the numbers are the fifth roots of 1, and

    Σ over k of 1/(k + 1/5)² = (25/2) [ (24/25) ζ(2) + L(2, χ₅) ] = π² (2 + 2/√5) = 28.5668513429…
    Σ over k of 1/(k + 2/5)² = (25/2) [ (24/25) ζ(2) − L(2, χ₅) ] = π² (2 − 2/√5) = 10.9115662614…

The left sides were computed by solving the differential equation with its source, and they agree with the L-values to
30 digits. Frobenius at p sends √5 to χ₅(p)√5 (24 of 24 primes below 100), so at p = 2 it exchanges the two values
of A. By hand at p = 2: with z a fifth root of 1, √5 = z + z⁴ − z² − z³, and squaring z gives −√5.

Source of the target: none was looked up for this row. The levels are elementary, and both constants were computed
independently here.

## Row 17: Rotating Molecule

| Step | Content |
|---|---|
| Action | ½ I Ω², with Ω the bivector of the angular velocity and the orientation a rotor R; for the wave, \|Dψ\|²/2I. |
| D | Σ B ∂_B over the three unit bivectors, with ∂_B f(R) the derivative of f(R exp(tB/2)) at t = 0. |
| D² | Scalar part: j(j + 1). Bivector part: D itself. Together D² − D = j(j + 1), so (2D − 1)² = (2j + 1)². Checked on 70 of 70 polynomials of degree up to 4. |
| Energy | E = the scalar part of D², in units ħ²/2I. The action gives it, because \|Dψ\|² is a scalar. Limit: the constant wave has E = 0. |
| Characters | label m = 2j + 1, which is the size of the first-order operator 2D − 1. |
| Extension | Q. |

**The full count.** The waves on the rotors number (2j + 1)² at each j: 1, 4, 9, 16, 25, 36, 49 for
j = 0, ½, …, 3. A factor 2j + 1 is the orientation in space and the other is the orientation about the molecule's own
axes. R and −R are one orientation, which leaves whole j. A molecule with all its atoms on one line is unchanged by
turns about its axis, and one wave of the second factor survives: 1, 3, 5, 7 states for j = 0, 1, 2, 3. A round molecule such
as methane keeps (2j + 1)².

**Lines of carbon monoxide.** The chain gives the lines j → j + 1 at frequencies in the ratio 1 : 2 : 3. The measured
lines are those of the NIST table of Lovas ([reprint](https://srd.nist.gov/jpcrdreprint/1.555771.pdf)).

| Line n = j + 1 | Measured, MHz | (line / n) over (line 2 / 2) |
|---|---|---|
| 2 | 230537.990 | 1 |
| 3 | 345795.975 | 0.999968 |
| 4 | 461040.766 | 0.999924 |
| 6 | 691473.048 | 0.999796 |
| 7 | 806651.770 | 0.999713 |

The rigid action holds to 3 parts in 10,000 over these lines. The remainder is a stretch, −4Dn³. With D = 0.1835 MHz fitted
on lines 2 and 3, lines 4, 6 and 7 are given to 0.02 MHz. The constant D is measured and is not derived here.

**Comparison (b), the partition function.** Z(t) = Σ (2j + 1) exp(−j(j + 1)t). In the label m, exp(−t/4) Z(t) is
the sum over odd m of m exp(−m²t/4), so its integral against tˢ⁻¹ is Γ(s) 4ˢ (1 − 2¹⁻²ˢ) ζ(2s − 1). No zero mode is
removed.

| s | Integral of the direct sum | Agreement |
|---|---|---|
| 2 | 16.8287966442343 | 16 digits |
| 3 | 128.5790416377778708650872 | 23 digits |
| 4 | 1536.724298730050388103 | 21 digits |

The high-temperature series follows from the values ζ(−1), ζ(−3), ζ(−5), … :

    Z = 1/t + 1/3 + t/15 + 4t²/315 + t³/315 + …

The published series has the same five terms ([Mangum and Shirley, equation 52](https://arxiv.org/pdf/1501.01703), after
McDowell 1988). By hand, the constant term: the sum over odd m gives (1 − 2) ζ(−1) = 1/12, the factor exp(t/4) times
1/t gives 1/4, and 1/12 + 1/4 = 1/3. At t = 1/50 the series and the direct sum agree to 17 digits.

**Turns, and where Frobenius acts.** The character of the odd label m at a turn is sin(mα/2)/sin(α/2).

| Turn | Character at m = 1, 3, 5, 7, … | Extension | Cases |
|---|---|---|---|
| half | χ₋₄(m) | Q(i) | 200 of 200 |
| third | χ₋₃(m) | Q(ω) | 200 of 200 |
| quarter | χ₋₈(m) | Q(√−2) | 200 of 200 |

By hand for the quarter turn: R = (1 + B)/√2 with B² = −1, so R + R³ = √2 B, whose square is −2. At p = 3,
R³ + R⁹ = R³ + R, and χ₋₈(3) = 1. The rule Rᵖ + R³ᵖ = χ₋₈(p)(R + R³) holds at 24 of 24 odd primes below 100.

**Comparison (d), an expectation value.** The quarter turn has the expectation value

    ⟨quarter turn⟩ = Σ χⱼ(quarter) exp(−tE) / Σ (2j + 1) exp(−tE),    weight exp(−tE), E = j(j + 1).

| t | Direct sums | From L(−2k, χ₋₈) and ζ(1 − 2k) | Relative difference |
|---|---|---|---|
| 1/50 | 0.0202816335934882 | 0.0202816326 | 5 × 10⁻⁸ |
| 1/20 | 0.0519467493587831 | 0.0519437279 | 6 × 10⁻⁵ |
| 1/2 | 0.555051614419357 | outside the series | |
| 1 | 0.798657878757902 | outside the series | |
| 2 | 0.965242729292932 | outside the series | |

The numerator and the denominator are treated separately. The numerator has the integral Γ(s) 4ˢ L(2s, χ₋₈), checked
to 14, 19 and 21 digits at s = 2, 3, 4. Its series at small t uses L(−2k, χ₋₈) = 1, −3, 57, −2763, … and is asymptotic,
which sets the accuracy in the table. The ratio of the two L-functions is not the expectation value.

The first term has a direct reading. As t → 0 the numerator tends to L(0, χ₋₈) = 1. A turn by α leaves two directions of
the axis in place, and each contributes 1/|1 − exp(iα)|². The same count holds for the three turns:

| Turn | Two directions | L-side at s = 0 |
|---|---|---|
| half | 2/4 = 1/2 | L(0, χ₋₄) = 1/2 |
| third | 2/3 | 2 L(0, χ₋₃) = 2/3 |
| quarter | 2/2 = 1 | L(0, χ₋₈) = 1 |

**Two equal nuclei.** Exchanging the nuclei is a half turn, with character χ₋₄(m) = (−1)ʲ. The sum over even j less
the sum over odd j is therefore the partition function of L(2s − 1, χ₋₄). All its terms in powers of t vanish
(L(1 − 2k, χ₋₄) = 0 for k = 1 to 4), so the two kinds become equal at high temperature up to terms of size exp(−π²/4t). The mirror
form of L(2s − 1, χ₋₄) agrees with the direct sum to 30 digits at 3 of 3 temperatures. For hydrogen gas, with the nuclear
weights 1 and 3 and the rotational constant 85.3 K taken from measurement:

| Temperature | Chain, share of para | Published ([Table 2.2](https://arxiv.org/pdf/quant-ph/0509046)) |
|---|---|---|
| 20 K | 99.82 % | 99.81 % |
| 77 K | 50.62 % | 50.47 % |
| 300 K | 25.07 % | 25.06 % |

## Row 18: Hydrogen

**From the action to the rotors of four dimensions.** The action is ½v² + 1/r, with mass and charge 1.

1. The action has two conserved quantities: the bivector L = r ∧ p, and the vector A = L·p − r/|r|, which is the direction of the
   axis of the orbit. In quantum mechanics L and p do not commute, and A is the symmetrised product. Any other ordering
   adds a multiple of iħp, which does not commute with the energy, so the order is fixed by conservation.
2. The commutator of two components of A is −2H times a component of L, up to iħ. For H < 0, L and A/√(−2H) close
   on the rotations of four dimensions, and (L ± A/√(−2H))/2 are two commuting copies of the derivative of row 17.
3. L ∧ A = 0 makes the two copies equal, with one label n. The waves are the waves on the rotors, n² for each n.

**The +2 is derived.** With p = −iħ∇ the exact identity is

    A² = 1 + 2H (L² + ħ²).

It holds on 35 of 35 polynomials of degree up to 4, which fixes an operator of this order. Without the term ħ² it fails
on 35 of 35. The term comes from the order of operators, and it is absent from the brackets of the classical action,
which is why those give −1/(4D²). With ħ = 1 and D² the sum over the two copies,

    4D² = 2 [L² + A²/(−2H)] = −1/H − 2,   so   E = −1/(4D² + 2).

In units: each copy has j(j + 1) = (n² − 1)/4, so D² = (n² − 1)/2, 4D² + 2 = 2n², and E = −1/(2n²) in units of
27.2114 eV (Hartree). By hand, n = 1: D² = 0 and E = −1/2. For n = 2: D² = 3/2 and E = −1/8. In the form of row 17 each copy
has (2D − 1)² = n², and −1/E is the sum of the two squares. The published form is H = −Ry/[2(J² + J′²) + 1]
([arXiv 2206.01108](https://arxiv.org/pdf/2206.01108)), which is the same with Ry = 1/2.

A second derivation has no brackets. With r = U e Ũ and U a spinor, ∇² over U equals 4|r| times ∇² over r (20 of 20
polynomials), and the equation becomes an oscillator of four dimensions with ω = √(−E/2) and ω(N + 2) = 1. The 2 is
the lowest state of four oscillators, ½ each. The waves that depend on r alone have N = 2(n − 1), which gives 2nω = 1 and
the same E.

**First match (a).** The solutions exp(−r/n) × polynomial at E = −1/(2n²) number 1, 4, 9, 16, 25 for n = 1 to 5
(5 of 5), and none exists at n = 3/2, 5/2, 7/2 (3 of 3). The published count is n² ([Pain](https://arxiv.org/pdf/2205.06151)). The spin
of the electron is not included.

**Q(i) does no work.** The labels n(1 + i) are the multiples of one number, and they are the whole numbers n. The sum
over states of |E|ˢ is Σ n² (2n²)⁻ˢ = 2⁻ˢ ζ(2s − 2), with no factor L(s, χ₋₄). Complex conjugation sends n(1 + i) to −i times
itself, so Frobenius changes a label by a unit at most. A test with unequal labels (m, n): the oscillator gives
E = −2/(m + n)² with mn states, and −1/(m² + n²) equals this only when m = n (16 of 16 pairs). The
norm of Q(i) is therefore not the energy in general, and its agreement for hydrogen is the identity 2n² = n² + n². The
unequal labels belong, by the literature, to a charge with a magnetic pole; that reading was not checked here.

**Second match (c).** The partition function Σ n² exp(t/2n²) diverges, so comparison (b) is not available. Fock's
kernel K = 1/(2π²|x − y|²) on the unit rotors has the value 1/n on the n² waves of label n. The sum of K⁴ over all states
is ζ(4 − 2) = ζ(2). Direct integration of the kernel gives 1.64493406684823, which is ζ(2) to 15 digits. The kernel is an
outside ingredient, used for this check only.

## Row 19: Oscillator in Three Dimensions

| Step | Content |
|---|---|
| Action | ½(v² − r²). |
| Derivative | a = (r + ∇)/√2 and its partner a⁺ = (r − ∇)/√2; H = Σ a⁺a + 3/2. The nine products a⁺ᵢaⱼ commute with H and close on U(3), which is U(1) times SU(3). |
| Characters | (N + 1, 1) for SU(3), and N for U(1). |
| First match (a) | 1, 3, 6, 10, 15, 21, 28 states at E = 3/2, 5/2, …, 15/2 (7 of 7), counted on polynomials. |

**Why the energy is linear.** H is the generator of the U(1), the one direction of U(3) that commutes with all the
others. The action gives it at first order in the generators, and D² of SU(3) is of second order. The two are tied
because all states here belong to one particle:

    H² = 3D² + 9/4,   checked on 84 of 84 polynomials of degree up to 6.

The energy is the positive root of this. The 9/4 is the square of the lowest energy, 3/2, and it comes from the order of
operators, as the +2 does for hydrogen. The chain's rule "energy from D²" therefore does not give this row directly: the
energy is the U(1) label, and the SU(3) part supplies the number of states.

**Q(ω) does no work in the energies.** The label N + 2 + ω has norm N² + 3N + 3. A prime divides such a norm at
1 + χ₋₃(p) values of N modulo p (25 of 25 primes), but the labels are one line of Q(ω) and are not closed under
multiplication. The numbers of states are not multiplicative in the norm (0 of 25 coprime pairs): norms 3 and 7 have 1 and 3
states, and norm 21 has 10. There is no Euler product over Q(ω).

**L-function.** The sum over states of E⁻ˢ is a difference of two zeta functions, and it is not one L-function:

    2ˢ⁻³ [ (1 − 2²⁻ˢ) ζ(s − 2) − (1 − 2⁻ˢ) ζ(s) ].

Comparison (b): Z(t) = 1/(8 sinh³(t/2)), the sum of the levels. Its integral agrees with Γ(s) times the formula to 22 digits
at s = 4 (2.628270222383733273697) and s = 6. The coefficients of t and t³ at small t are 17/1920 and −457/967680, and they are the values at s = −1
and s = −3, to 20 digits. Comparison (c), s = −1: twice 17/1920 is 17/960, the published energy of the vacuum of a Weyl spinor
on a three-sphere ([Mariño, equation 5.56](https://arxiv.org/pdf/1104.0783)), which has the same energies and twice the states. This is a
recognised agreement of two spectra, and the chain was not run on the spinor field.

**Elliott's bands.** Two ingredients come from outside: the force between nucleons, −κ q², with q the part of
the SU(3) generators that is not a rotation; and the rule of Pauli for nucleons with four states of spin and
charge, which gives four nucleons the character (8, 0) in ²⁰Ne. After them the chain gives the band. The generators split as
D² = q² + L²/4 (84 of 84), so within one character

    E(L) = (κ/4) L(L + 1),   L = 0, 2, 4, 6, 8 for (8, 0), and no L = 10.

The published band is the ground band of ²⁰Ne ([arXiv 2011.01976, Table 3](https://arxiv.org/pdf/2011.01976);
[TUNL](https://nucldata.tunl.duke.edu/nucldata/HTML/A=20/20Ne_1998.shtml)), with the assignment (8, 0) from
[nucl-th/0110030](https://arxiv.org/pdf/nucl-th/0110030).

| L | Measured, MeV | Over the first, measured | Over the first, chain | E / L(L + 1) |
|---|---|---|---|---|
| 2 | 1.63 | 1 | 1 | 0.272 |
| 4 | 4.25 | 2.60 | 3.33 | 0.212 |
| 6 | 8.78 | 5.37 | 7 | 0.209 |
| 8 | 11.95 | 7.31 | 12 | 0.166 |

The values of L agree (5 of 5). The spacing fails at 3 of 3 ratios, and by 39 % at L = 8. The source gives the L = 8 level in
brackets and argues that it does not belong to the band. For ⁸Be, with (4, 0), L = 0, 2, 4 agrees and the ratio is
3.75 against 3.33. Its levels, 3.03 and 11.35 MeV, were entered from memory and not found in a source.

## What Failed

- The action's classical brackets give −1/(4D²) for hydrogen; the operator identity is needed.
- Reading the energy as −1/norm in Q(i) fails for unequal labels.
- Counting states by the norm of Q(ω) gives no Euler product for the oscillator.
- The single constant κ does not fit ²⁰Ne.

## Open

- Row 17: the stretch constant D from an action with a spring between the atoms.
- Row 17: a turn whose order mixes several characters (a sixth or a fifth), where the extension has degree above 2.
- Row 18: the electron with its spin, where ∇ acts on the multivector field.
