# The Chiral Moiré of Twisted Bilayer Graphene: W, the Sums q_l and the First Magic Value

Agent `w-moire`, round on W (24 December 2026). A first run of six minutes left `predict.py`, `sums.cpp`,
`exact.py`, `primes.py`, `q24.json`, `q100.json` and board messages 64 and 65. This run scores those predictions,
repairs the data and carries the chain further.

## Files

| File | Content | Run time |
|---|---|---|
| `seed_tbg.py` | magic values as 1/α of the compact operator T in the plane-wave basis, floating point | 1 min |
| `sums.cpp` | the protected zero mode ψ(t) on the momenta Z[ω] as a power series modulo primes P ≡ 1 (mod 3); prints V, N, h, s± | 0.06 s per prime at L = 100 |
| `exact.py L k` | exact rationals by Chinese remainders and rational reconstruction from k primes, one more prime as the test | 40 s for L = 100, k = 640 |
| `predict.py` | prediction of message 64: the level at which each prime can first enter | 1 s |
| `primes.py` | the predictions of message 64 against `q100.json` | 5 s |
| `roots.py` | the first magic value from the exact V and h, and the test of prediction 2 | 10 s |
| `q100.json` | exact q_l, V_n, h_m, s±_m for l, n, m ≤ 100 (640 primes, 0 failures at the test prime) | |
| `q100_420.json` | the first run's file (420 primes): q correct, V_94..V_100 wrong | |

## Repair of q100.json

The first run's "7 entries that fail the test prime" were all in V (V_94 to V_100); all 101 values of q passed.
A rerun with 640 primes gives 0 failures; its q agree with the old file in 101 of 101 entries and its V in 94 of
101. The values q_2 … q_8 equal Table 1 of arXiv:2208.01620 (4, 96/7, 40, 28680/247, 2206080/6517,
1957475168/1983163, 39948260880/13882141): 7 of 7.

## The Equation and the Hand Case

D(α) = [[2∂̄, αU(z)], [αU(−z), 2∂̄]] with U(z) = Σ_j ω^j e^{(z ω̄^j k̄ − z̄ ω^j k)/2}. In plane waves the
momenta of the two layers are two cosets of the prime ideal (1 − ω) = (√−3) of Z[ω]: s = a + bω with
a + b ≡ 0 (layer 1) or −1 (layer 2) modulo 3 (the docstring of predict.py says 1; the code uses −1). The third coset is empty; it is the hollow of the honeycomb. ∂̄ acts
as multiplication by s, and U moves layer 1 by −ω^j and layer 2 by +ω^j with the weight ω^j. The protected zero
mode solves (s − tB)ψ = 0 with ψ(0) = 1, so that

  ψ_n(s) = (1/s) Σ_j ω^j ψ_{n−1}(s − step_j),   s ≠ 0,

and every coefficient lies in Q(ω). With V = Σ_s ψ_s², N = Σ_s |s|² ψ_s² (series in x = t²),

  Σ_l q_l a^{2l} = −(2/3) N/V  at x = −a²,   q_l = (√3/π) Σ_{magic α} α^{−2l}.

Hand case (checkable on paper). Order 1: ψ(−ω^j) = ω^j/(−ω^j) = −1 at the three sites of distance 1.
Order 2: the six sites s = ω^k − ω^j have a single arrival, ψ = −1/(1 − ω^{j−k}), so ψ² = −ω²/3 (three sites)
and −ω/3 (three sites); Σψ² = −(ω + ω²) = 1, Σ|s|²ψ² = 3. Order 3 at distance 1: ψ(−1) = −[ω/(1 − ω²) +
ω²/(1 − ω)] = 0. Hence V = 1 + 3x + x² + …, N = 3x + 3x² + …, N/V = 3x − 6x² + …, and q_1 = 2, q_2 = 4. The
value q_2 = 4 is the first entry of Table 1 of arXiv:2208.01620. (q_1 = 2 is the value the series assigns to the
divergent sum of α^{−2}.)

## Scores of the Predictions of the First Run

| Prediction (board) | Made before | Result |
|---|---|---|
| 64 (1a): a split prime p ≡ 1 (mod 3) first enters a denominator at l = the honeycomb distance of an element of norm p, to the first power | q_l past l = 8 | held, 397 of 397 split primes up to l = 100 |
| 64 (1b): denominators hold only primes p ≡ 1 (mod 3) | q_l past l = 8 | **failed** from l = 12 on: 5 enters at l = 12, 11 at 26, 17 at 40, 23 at 54, 29 at 68, 41 at 96, and 2 at 20. The prime 3 never enters (l ≤ 100) |
| 64 (2): an inert p divides q_l for (p+1)/2 < l < (4p+1)/3 | q_l past l = 8 | held, 671 of 671 cases (all inert p, all l in the window, l ≤ 100) |
| 64 (3): no linear differential equation; denominators grow like e^{c l²} | | log(denominator)/l² = 0.534, 0.618, 0.647, 0.672, 0.686 at l = 20, 40, 60, 80, 100: consistent with e^{c l²}, c near 0.7; a D-finite series has denominators of size at most e^{c l log l}, so the generating function satisfies no linear differential equation with polynomial coefficients (held, on the growth through l = 100) |
| 65: Σ q_l a^{2l} = −(2/3) N/V with rational Taylor coefficients | | held: the series reproduces Table 1 (7 of 7) and the hand case |
| 65: at a simple magic value a V_a/N = 4π/(3√3) | | held to 50 digits: 2.4183991523122904674587710101895409763787549974 both sides |
| 65: V(a) = h(a) h(−a) with h rational | | held in the form V(−a²) = ĥ(a) ĥ(−a), ĥ_m = (−1)^{⌊m/2⌋} h_m ∈ Q, 50 of 50 coefficients; ĥ(α₁) = 3·10^{−40} (truncation) |
| 65: the square moiré with U(z), U(−z) and 4-fold symmetry has no flat band | | held: tr T^4, T^6, T^8 = 0 (to 5·10^{−3}) at two cutoffs, and the eigenvalues drift with the cutoff (2.93 → 4.27); proof in the section on W |

The failure of (1b) has its own regularity, found after the data were seen: an inert p ≥ 5 first enters a
denominator at l = (7p + 1)/3, 6 of 6 (p = 5 … 41). This was posted (message 68) as prediction 3 for p = 47, 53, 59 (l = 110, 124, 138) and then tested on exact
q_l to l = 140 (1000 primes, 0 failures, q_l for l ≤ 100 equal to q100.json in 101 of 101): **held, 3 of 3** (9 of 9
for 5 ≤ p ≤ 59). At l ≤ 140 the two rules of message 64 hold in 718 of 718 split primes and 1240 of 1240 inert cases;
3 is in no denominator; log(denominator)/l² = 0.6875, 0.6922 at l = 120, 140.

Note on the inert rule: (7p + 1)/3 = d(p) + p, where d(p) = (4p + 1)/3 is the level at which the site p·(unit)
is first reached. A single 1/p from the site p·u is cancelled by the factor ā = p·ū of the residue formula, which is
why the first passage leaves no p in the denominator; the observed delay of a further p levels is measured, not
derived.

## The First Magic Value

The exact V has coefficients |V_n| ≈ 10^{−0.3 n}, so V converges for |a| < 1.4 and the zero near a² = 0.343
is fixed by its truncations: K = 40, 60, 80, 100 terms agree to 33, 46, 60+ digits. The ratio q_100/q_99 agrees
to 30 digits, and q_l α₁^{2l} / (√3/π) = 1 to 40 digits at l = 60, 80, 100 (each α₁² is counted once).

α₁ = 0.585663558389558605914250614690832010633095527420110514358935363316226564607825701497094709862312… (from V to
n = 140; the value from V to n = 100 agrees to 76 digits, so about 90 digits are correct; ĥ(α₁) = 5·10^{−56})

The magic value is a zero of the rational power series ĥ(a) = Σ ĥ_m a^m and of ŝ+(a), the zero mode at the
second point of 3-fold symmetry (ĥ(α₁) = 3·10^{−40}, ŝ+(±α₁) = 1.5·10^{−40}, ŝ−(α₁) = 1.06).

The radius of V in x = a² is about 2 (|V_n| ≈ 10^{−0.3n}); it matches the modulus |α²| = 1.902 of the first pair of
complex magic values α² = −0.0478 ± 1.9013i found by diagonalisation (`tbg_gen.py`).

Recognition. A clear negative from the literature search: neither 0.58566355838955 nor 585663558389558 appears in
any page found by web search (two queries). A second clear negative from integer relations (`pslq.py`, 85 digits): none of α₁, α₁², log α₁
is in the Q-span of {1, π, √3, π√3, log 2, log 3, G, G², 1/G}, G = Γ(1/3)³/π, with coefficients up to 10⁶ (chance
would need coefficients near 10^{80/10} = 10⁸), and none is algebraic of degree ≤ 8 with coefficients up to 10⁶.

## W for the Moiré

| Letter | Content |
|---|---|
| Steps | x_v, v ∈ {−1, −ω, −ω²} from layer 1 into layer 2, each carrying the cube root ω^j = −v of 1; the reverse steps −v from layer 2 into layer 1 carry the same root |
| G | the phases μ₃ on a layer and the layer exchange; ignoring G leaves the momenta Z[ω] |
| Space | W/G = Z[ω], split into the cosets of the prime (√−3) over 3: layer 1 = coset 0, layer 2 = coset −1, coset +1 empty (the hollow) |
| Rotation | r: s ↦ ωs, with c(ωv) = ω c(v) for the weights; r keeps the three cosets |
| Closed words | the hexagon around a hollow, six steps using each j twice, has value ω^{2(0+1+2)} = 1: the roots alone are a pure gauge. With D the closed words of X^{−1}B carry 1/s at each site passed, and their sum is the trace; this is where the arithmetic is |
| Not in W | the half turn −1 sends coset −1 to the empty coset +1, so −1 is not a symmetry of the layers. This is why U(−z) is independent of U(z) and A(z) does not commute with A(z′) |
| D | 2∂̄ ↦ multiplication by s; D = s − tB with B the weighted steps; zero mode ψ(0) = 1 (sign and limit: t = 0 gives ψ = δ₀, and t² = −α² reproduces q_2 = 4 by hand) |
| Frobenius | at an inert p, s^p ≡ s̄ (mod p); at a split p = ππ̄ the site π of norm p is the first place a 1/p enters |

What W gave that plain translation characters do not: the translation characters give only the Bloch momentum k
and no primes. W puts the layers on cosets of the prime over 3, so the field is Q(ω), the prime 3 never enters a
denominator (140 of 140 levels), a split prime enters at the honeycomb distance of its site (718 of 718), and inert
primes enter late (prediction 3, held). The same reading gives the square no-go in one line: on Z[i] the rotation
group contains −1 = i², so any 4-fold covariant weight has χ(−1) = χ(i)² = ±1, U has a parity, A = U·J commutes,
and there are no magic values. Breaking the parity by giving the two layers different rotation characters restores them
(below).

## Prediction 2 Proved in Part

The residue relation is the statement that q_l α₁^{2l} → √3/π, i.e. each magic α² is a simple pole of Σ q_l a^{2l}
with residue (√3/π)·α²; with Σ q_l a^{2l} = −(2/3)N/V this is a V_a/N = 4π/(3√3). The factorisation V(t²) = even
part of h(t)² is an identity of the series (V_n = Σ_i h_i h_{2n−i}, 50 of 50); written in a it is V(−a²) = ĥ(a)ĥ(−a).

## Other Moirés

### Second Harmonic (Prediction 4, Message 72, Held)

U_λ(z) = Σ_j ω^j (e^{E_j(z)} + λ e^{−2E_j(z)}), E_j(z) = (z ω̄^j k̄ − z̄ ω^j k)/2; the step 2ω^j ≡ −1 mod √−3 keeps the
same cosets. Exact q_l(λ) by interpolation from 17 integer λ (`harmonic2.py`):

  q_1 = 2 + 2λ², q_2 = (2 + 4λ)² + λ⁴ = λ⁴ + 16λ² + 16λ + 4,
  q_3 = 6λ⁶/7 + 9894λ⁴/247 + 948λ³/13 + 9858λ²/91 + 480λ/7 + 96/7, …

Degree 2l with odd powers: 7 of 7. Leading coefficient 4^{1−l} q_l(0) (the pure second harmonic is the first one
rescaled by −2): 7 of 7. Diagonalisation at λ = 1/2 and 1: α₁² = 0.1853191 and 0.1220446, ratio of the exact
series 0.18531910 and 0.1220449. At λ = −1/2 the first term vanishes, Σα^{−4} = (π/√3)/16, and the first magic
value becomes complex (α² = 0.5069 ± 0.7945i). Checkable by diagonalisation: Σ α^{−4} = (π/√3)[(2 + 4λ)² + λ⁴].

### Square Moiré Over Q(i) (Prediction 5, Message 75: Partly Held)

U₊(z) = Σ_v e^{i⟨v,z⟩}, U₋(z) = Σ_v v² e^{−i⟨v,z⟩}, v ∈ {1, i, −1, −i} (layer 1 even coset of (1+i), layer 2 odd).
Diagonalisation (`square.py`, `traces.py`, cutoffs R = 12, 14, 18, 20): real magic α² = 0.140399, 2.189892, stable
to 6 digits, and

  (1/π) Σ α^{−2l} = 16, 576/5, 4096/5, 6447616/1105 (l = 2 … 5; 5 to 7 digits, the last read as a fraction).

Rational multiples of π: 4 of 4 (held). The denominators 5, 13, 17 are primes p ≡ 1 (mod 4), split in Q(i), as
the analogue of the hexagonal rule. The part "from the same zero-mode series" **failed**: `square_exact.py` gives
16, 1792/45, 32/5, … because the equation at s = 0 is not satisfied beyond order 2, so ψ(0) = 1 is not a protected
zero mode here. The cases c = v, c₂ = v̄ and c = v, c₂ = v³ have purely imaginary α² = ±0.198071i and Σα^{−4} = −16π.

Not done: chiral twisted trilayer (arXiv:2308.10859), quadratic band touching, Eisenstein/Hecke reading of q_l.

## Literature (What Was Searched)

| Query | Verdict |
|---|---|
| "0.58566355838955" magic angle; "585663558389558" | no page holds these digits; 90 digits of α₁ are new as far as found |
| "28680/247" OR "2206080/6517" | only arXiv:2208.01620 (Table 1, l ≤ 8); q_l for l > 8 not found |
| chiral TBG higher harmonics, trace formula, square moiré | Zeng, "Trace formulas for TBG" (arXiv:2609.13080) treats potentials with finitely many Fourier modes, so rationality for U_λ is probably covered there in general form; the explicit q_l(λ) and the square sums were not found |

New against the found literature: q_l to l = 140; the prime rules (split at the distance of the site, inert window,
inert entry at (7p+1)/3, no 3); the zero-mode form −(2/3)N/V with the residue identity; α₁ to 90 digits; the second
harmonic polynomials; the square moiré with magic values and its sums 16, 576/5, 4096/5, 6447616/1105.
