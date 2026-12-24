# Gravity: The Schwarzschild System

Agent `gravity-schwarzschild`, 23 December 2026. Units G = c = 1, M = 1 where not stated. The method of
mining/gravity/ (Regge, meshes) is not used.

## Predictions, Written Before Any Computation

| # | Prediction | Reason from the characters |
|---|---|---|
| P1 | The connection Ω of the Painlevé–Gullstrand gauge carries √(2M/r), so at a rational radius its values lie in Q(√(2Mr)): Q(√6) at the photon sphere 3M, Q(√2) at 4M, Q(√3) at 6M, Q at the horizon 2M. | Ω is built from h, which holds the infall speed √(2M/r). |
| P2 | The curvature, as a map of bivectors, has rational eigenvalues on Schwarzschild: −2M/r³ on the two radial bivectors, M/r³ on the four others (sum 0, as in vacuum). For Kerr the eigenvalue becomes −M/(r − I a cos θ)³, with I the pseudoscalar: Q(i) enters through I. | the map commutes with I and with the rotations about e_r |
| P3 | For a whole-number orbit, the precession per orbit is 2√(r₁r₂)·ω − 2π with ω a period of the orbit curve; for rank 0, ω = L(E, 1)/q with q rational; for rank 1, ω·R = L′(E, 1)/q′ with R the regulator and q′ rational. | rationality of L(E,1)/Ω (rank 0, a theorem) and Gross–Zagier (rank 1) |
| P4 | The orbit curves have three rational roots, so full rational 2-torsion, and bad primes only among those dividing 2, the radii, and the root differences. | the turning points are rational |
| P5 | A circular orbit is a double root. Its node has slopes ±√(6M/r − 1) (in units where the cubic is normalised), so the node carries the field Q(√(r(6M − r))): split and real for unstable orbits 3M < r < 6M, imaginary for stable orbits r > 6M. Q(i) appears at r = 8M and Q(ω) = Q(√−3) at r = 24M; χ₈ (Q(√2)) at the marginally bound orbit 4M; the trivial character at the photon sphere (light); the ISCO 6M is a cusp with no character. Frobenius check: the nonsingular points of the nodal curve number p − χ(p). | the tangent slopes at a double root |
| P6 | Kerr: the equatorial photon orbit √r = x solves x³ − 3x ± 2a = 0, Galois group S₃ unless 1 − a² = 3t², when it is cyclic (a = ½ gives the real cyclic cubic field of conductor 9, inside Q(ζ₉)). The equatorial ISCO solves x⁴ − 6x² ± 8ax − 3a² = 0, with Galois group S₄ for a generic rational a. | the formulas of Bardeen, Press and Teukolsky hold cube roots |
| P7 | Eikonal quasinormal frequencies 3√3 M ω = (l + ½) − i(n + ½) lie in Q(i, √3) = Q(ζ₁₂)/M, the top of the README's ladder; the exact frequencies are not algebraic of small degree. | the photon sphere gives √3, the split node with slope 1 gives the damping |

## 1. The Derivative and the Connection

**Action and D.** Gauge theory gravity (Lasenby, Doran and Gull 1998): the action is the scalar part of the curvature
R = the bivector part of D², with D = h(∇) + Ω. Varying Ω gives the torsion-free condition, which fixes Ω from h;
varying h gives the Einstein equation, in vacuum the vanishing of the Ricci part of the curvature map. The
Painlevé–Gullstrand h sends the flat frame {γ₀, e_r, e_θ, e_φ} to the derivatives d_t − v d_r, d_r, (1/r)d_θ,
(1/(r sin θ))d_φ, with v = √(2M/r) the Newtonian escape speed. [ga_derivation.py](ga_derivation.py) (2 s, exact) checks:

| Check | Result |
|---|---|
| vacuum equation (Ricci part of R = 0) | holds, exactly |
| sign and Newtonian limit | the free-fall frame is a geodesic and has d²r/dτ² = −M/r² exactly (proper time) |
| Ω(γ₀) | 0 |
| Ω(e_r) | −(v/2r) γ₀∧e_r |
| Ω(e_θ) | (v/r) γ₀∧e_θ + (1/r) e_r∧e_θ |
| Ω(e_φ) | (v/r) γ₀∧e_φ + (1/r) e_r∧e_φ + (cot θ/r) e_θ∧e_φ |
| curvature map | R(B) = −(M/2r³)(B + 3 σ B σ), σ = γ₀e_r, on 6 of 6 basis bivectors |
| connection in the Dirac operator, ½ Σ g^a Ω(g_a) | flat part −(1/r)e_r − (cot θ/2r)e_θ; gravity part −(3/4)(v/r) γ₀ ([dirac_connection.py](dirac_connection.py)) |

**Characters.** D commutes with time translations and with rotations: h and Ω are invariant under both. A wave is
exp(−iEt) times a character of SU(2), sin((2j+1)α/2)/sin(α/2), as in rows 17 and 19. Ω does not change E or j: it
acts on the radial part only. Its gravitational part is a multiple of v/r = √(2M/r³), so at a rational radius its
values lie in Q(√(2Mr)) (P1: Q(√6) at 3M, Q(√2) at 4M, Q(√3) at 6M, Q at 2M; this is built into h and is not a
discovery). On a spinor the connection adds (3/4)(v/r) to v ∂_r, so the radial derivative becomes
v r^(−3/4) ∂_r r^(3/4): the connection shifts the weight of the wave under dilations of r by 3/4.

**Commutators of D.** The curvature eigen-bivectors are γ₀∧e_r and e_θ∧e_φ = its dual, with eigenvalue −2M/r³, and the
four bivectors containing one of e_θ, e_φ with one of γ₀, e_r, with eigenvalue M/r³. Sum 0 (vacuum). Read with the
pseudoscalar I as the imaginary unit, R(B) is multiplication by −M/r³ on a complex 3-space, with the σ direction
weighted −2 and the two others +1: the eigenvalues are rational multiples of M/r³, field Q (P2, Schwarzschild part:
confirmed). The Kerr part of P2, −M/(r − I a cos θ)³, is the known Ψ₂ of Kerr (Doran and Lasenby, *Geometric Algebra
for Physicists*, ch. 14), recognised and not derived here. There Q(i) enters with i = I, the pseudoscalar.

## 2. The Orbits

**The curve from D on the characters** ([ga_derivation.py](ga_derivation.py), step 5). A character of the symmetry
group has frequencies E (time) and L (rotation). Its frequency vector is k = ∇S with S = −Et + Lφ + S_r(r), and D
takes it to p = h(k). The mass shell p² = m² is one equation in k_r. The wave moves with the group velocity, the
k-gradient of the mass shell. Eliminating k_r and the parameter gives, for both roots k_r,

    (du/dφ)² = 2M u³ − u² + 2M m² u/L² + (E² − m²)/L²,     u = 1/r,

exactly. For m = 1 the roots satisfy u₁ + u₂ + u₃ = 1/(2M). Gap at this link: the mass shell is the leading order of
D² on exp(iS) (the ray limit), and the motion of a body is identified with the group velocity of its wave.

**Precession as a period** ([orbit_curves.py](orbit_curves.py), 50 s, [orbit_curves.json](orbit_curves.json)). For
whole turning radii r₁ > r₂ (M = 1) the substitution X = 2r₁r₂u gives E: Y² = (X − 2r₂)(X − 2r₁)(X − (r₁r₂ − 2r₁ − 2r₂)),
all coefficients whole for every pair, and dφ = √(r₁r₂) dX/Y. All 624 bound pairs with r₁ ≤ 40:

| Statement | Cases |
|---|---|
| precession per orbit = 2√(r₁r₂)·ω − 2π, ω = ∫ dX/Y between the two turning points, at 35 digits | 624 of 624 |
| rank 0: L(E, 1)/ω rational (residual below 10⁻³⁰; values 4, 8, 16, 2, 32, … ) | 275 of 275 |
| rank 1: L′(E, 1)/(ω · height of the generator) rational | 291 of 291 with a generator found; ellrank found none for 8 more |
| ranks 0, 1, 2, 3 | 275, 299, 47, 3 |
| torsion exactly Z/2 × Z/2 (P4 predicted at least this) | 624 of 624 |
| primes of the conductor divide 2 × the root differences (P4; this follows from the discriminant) | 624 of 624 |
| in the LMFDB (conductor ≤ 500,000) | 329 of 329 asked; the other 295 have larger conductors |

By hand ([frobenius_hand.py](frobenius_hand.py)): r₁ = 13, r₂ = 5 gives Y² = (X − 10)(X − 26)(X − 29), the curve
57.c2. Modulo 5 the roots are 0, 1, 4; X = 2 gives 2·1·3 = 6 = 1, a square, and X = 3 gives 3·2·4 = 24 = 4, a square;
with the three roots and the point at infinity, #E(F₅) = 3 + 2 + 2 + 1 = 8, so a₅ = 5 + 1 − 8 = −2. The counts agree
with the LMFDB curve at 22 of 22 primes below 100. Here q = 1, and the precession per orbit is
2√65 · L(57.c, 1) − 2π = 11.216788000492554700295 rad, equal to the direct quadrature at 25 digits.

**Complex multiplication at periastron 6M** ([cm_orbits.py](cm_orbits.py), 5 s). Prediction written before the scan:
j = 1728 (complex multiplication by Z[i]) exactly when r₂ = 6M, because then u₂ = 1/6 is the midpoint of u₁ and u₃.
Among 43,655 bound whole-number orbits with r₁ ≤ 300, 294 curves have a CM j-invariant; all 294 have r₂ = 6 and
j = 1728, and all 294 orbits with r₂ = 6 are among them. Then ω = πG/√(2r₁ − 12), with G = 1/agm(1, √2) Gauss's
constant, and for every r₁ > 6, whole or not,

    precession per orbit = 2πG √(3r₁/(r₁ − 6)) − 2π,

at 25 digits for 5 of 5 values of r₁; the parabolic limit is 2πG√3 − 2π = 2.79988850162789639 rad per passage.
Known content: in Darwin's form of the precession, 4√(p/(p − 6 + 2e)) K(k) − 2π with k² = 4e/(p − 6 + 2e), periastron
6M gives k² = ½ for every e. No source found that states the lemniscatic case or its Z[i] multiplication.

## 3. Degenerations and Their Characters

([degenerations.py](degenerations.py), 1 s.) In the plane of characters (E², L²) the curve degenerates on
27E⁴L² − E²L⁴ − 36E²L² + L⁴ + 8L² + 16 = 0. Its cusp, the triple root, is the ISCO: u = 1/6, E² = 8/9, L² = 12, so
E = 2√2/3 ∈ Q(√2) and L = 2√3 ∈ Q(√3); the binding energy 1 − √(8/9) lies in Q(√2). E = 1 gives the marginally bound
orbit u = 1/4, L = 4, in Q. Light has its double root at u = 1/3 exactly when b² = 27, so b = 3√3 ∈ Q(√3). All as
predicted.

**The node carries a character (P5).** A circular orbit at radius r is a double root; the tangent slopes there are
±√(6/r − 1). The nonsingular points of the nodal curve number p − χ(p), with χ the character of Q(√(r(6 − r))):

| r/M | slope² | kind | field | cases |
|---|---|---|---|---|
| 3 (light) | 1 | split node, the photon sphere | Q | 44 of 44 primes |
| 4 | ½ | split node, marginally bound | Q(√2), χ₈ | 44 of 44 |
| 5 | 1/5 | split node | Q(√5) | 43 of 43 |
| 6 | 0 | cusp, the ISCO | none (count p) | 44 of 44 |
| 7 | −1/7 | acnode, stable | Q(√−7) | 43 of 43 |
| 8 | −¼ | acnode | Q(i) | 44 of 44 |
| 9 | −⅓ | acnode | Q(ω), not predicted (P5 named only 24M) | 44 of 44 |
| 10, 12, 24, 50 | −2/5, −½, −¾, −22/25 | acnode | Q(√−10), Q(√−2), Q(ω), Q(√−22) | 43, 44, 44, 42 of the same |

The slope is physical. For 3M < r < 6M it is the instability exponent per radian of φ; at the photon sphere it is 1,
so the exponent per unit time is 1/(3√3 M), the orbital frequency. For r > 6M it is i times the ratio of the radial
to the orbital frequency, √(1 − 6M/r): Q(i) at 8M is the ratio ½, and Q(ω) at 9M and 24M are the ratios 1/√3 and √3/2.

**Kerr (P6).** The equatorial prograde photon orbit √r = x solves x³ − 3x + 2a = 0 and the ISCO solves
x⁴ − 6x² + 8ax − 3a² = 0 (both checked at a = 0 and 1). With x = 2cos θ the photon equation is cos 3θ = −a, a
trisection.

| Polynomial | Galois group | Cases |
|---|---|---|
| photon cubic | cyclic exactly when 1 − a² = 3t², else S₃; a = ½ gives x³ − 3x + 1, the cubic field of conductor 9 inside Q(ζ₉) | 10 of 10 values of a (cyclic at ½, 1/7, 11/14, 13/14) |
| ISCO quartic | S₄ at 9 of 10 values; D₄ at a = 13/14, where the resolvent (z + 1)³ = (1 − a²)(3z + 1) has the root z = −13/7 | 9 of 10 as predicted |
| ISCO quartic, discriminant | −6912 a²(1 − a²)² = −3 × a square, for every a | exact |
| ISCO, the sign of Frobenius on the four roots | χ₋₃(p), for every spin | 12 of 12 values of a, 299 or 300 primes each |

The discriminant result was found after the Galois table and then tested: the sign of Frobenius on the ISCO roots is
the character of Q(ω) at every spin, so L(s, χ₋₃), the L-function of SU(3) in the README, is a factor of the Artin
L-function of every Kerr ISCO. The photon cubic's sign is the character of Q(√(3(1 − a²))). The sign rule itself is
Stickelberger's theorem once the discriminant is known. The extremal ISCO, r = M with E = 1/√3, gives Q(√3).

## 4. Light

The light curve Y² = 2Mu³ − u² + 1/b² has the rational point P = (u, Y) = (0, 1/b), the ray at infinity. The
deflection is an incomplete integral, not a period: with η² = X³ − X² + 4/b² (X = 2u, M = 1),

    deflection = 2ω − 4 z(P) − π,

with z the elliptic logarithm of PARI, at 16 digits for b = 6, 7, 10, 20, 100 (5 of 5, [measured.py](measured.py)).
P has height 0.138, 0.297, 0.257, 0.266, 0.536: a point of infinite order. Precession is a period; bending is the
elliptic logarithm of a point of infinite order.

## 5. Waves and Quasinormal Frequencies

([qnm.py](qnm.py), 2 s.) The eikonal rule, 3√3 M ω = (l + ½) − i(n + ½), puts the frequencies in (1/3√3 M)·Z[i]·½,
i.e. in Q(i, √3) = Q(ζ₁₂), over M (P7). The √3 is the photon sphere's b; the damping is the split node's slope 1
times the orbital frequency (section 3). Leaver's continued fraction gives the exact values; the gravitational
l = 2, n = 0 mode is Mω = 0.373671684418042 − 0.088962315688936 i, the published value. The ratio to the eikonal
value tends to 1 as l grows (1.0003 at s = 0, l = 10). PARI's algdep at degree 4 and 25 digits returns only
relations with coefficients near 10⁶, the size expected for an arbitrary number: no algebraic structure of degree ≤ 4
appears in the exact frequencies. Known exact facts with algebraic content, not recomputed: the algebraically special
frequency Mω = −i(l − 1)l(l + 1)(l + 2)/12 (Chandrasekhar), and the highly damped limit Re Mω → ln 3/(8π) (Motl 2002).

## 6. Measured Numbers

| Orbit | Chain (curve's period) | First order | Published | Source |
|---|---|---|---|---|
| Mercury | 42.9805222″ per century | 42.9805171″ | 42.98″ | Nobili and Will, Nature 320, 39 (1986), read in Berche and Medina, arXiv:2402.04643, Table 2; Clemence 1947: 43.03 ± 0.03 |
| PSR B1913+16 | 4.2266648° per year, test body of mass M | 4.2265976° | 4.226598(5) | Weisberg, Nice and Taylor 2010, arXiv:1011.0718, Table 3 |
| Light at the Sun's edge | 1.7511976″ | 1.7511866″ (4M/b) | γ = 0.9998 ± 0.0003, i.e. 1.7510 ± 0.0003″ | Fomalont et al. 2009 (VLBA), from a search summary, not read |

Inputs from outside: GM☉/c², Mercury's mean elements a = 0.38709893 AU, e = 0.20563069, P = 87.96926 d, R☉ = 6.957 × 10⁸ m,
and the pulsar's Pb, e and M. What the chain adds: the exact test-body value as a period, which differs from the first
order by 1.2 × 10⁻⁷ (Mercury, far below the 0.1% of the measurement) and 1.6 × 10⁻⁵ (the pulsar). What it does not add:
for the pulsar the total mass 2.828378 M☉ is itself obtained from the measured advance with the first-order formula, so
the first-order agreement is circular; and the second-order terms of a two-body orbit depend on the mass ratio
(Damour and Schäfer 1988), which a test-body curve does not contain. The measured orbits have decimal elements, so
their curves have huge conductors, and no L-value is attached to them; the chain matches them through the period only.

## 7. Known, Relabelled, Gained

- Known: Hagihara's elliptic solution (1931) and Darwin's precession formula; the rationality of L(E, 1)/Ω at rank 0
  (modular symbols) and Gross–Zagier at rank 1; the ISCO, marginal and photon numbers; Kerr's Ψ₂; Leaver's method and
  the eikonal QNM rule.
- Relabelled: the precession as a period and, at rank 0, as 2√(r₁r₂)L(E, 1)/q − 2π; the tidal eigenvalues as the
  curvature map's eigenvalues; Stickelberger's sign rule.
- Gained (no source found): every circular orbit as a node whose character is that of Q(√(r(6M − r))), 11 of 11 radii,
  with Q(i) at 8M and Q(ω) at 9M and 24M; complex multiplication by Z[i] exactly at periastron 6M (294 of 294) with the
  closed form through Gauss's constant; the Kerr ISCO discriminant −3 × a square at every spin, so χ₋₃ on every ISCO;
  bending as the elliptic logarithm of a rational point of infinite order.
