# One Operator, Two Sides: Lean Proofs

The derivative is D = d + δ, the coboundary plus the boundary, and F = d∘d is the field.

| File | Statement |
|---|---|
| [WaveNumber.lean](WaveNumber.lean) | **One derivative gives waves and algebraic numbers together.** D = ∇ + A with any finite number of directions, A in any group G with a matrix form, varying from point to point, and any curvature. A solution of Dψ = λψ is a pair, a wave ψ and a number λ. A map σ of the numbers carries it to the pair (σψ, σλ) of the moved D, and of the same D when σ keeps its entries (`galois_pair`, on finite and infinite sets of points). On a finite set of points λ is algebraic when the entries of D are (`number_algebraic`). Case: X + Y with XY = −YX has the numbers ±√2, and Frobenius at p keeps each pair for p = ±1 modulo 8 and swaps them otherwise (`frobenius_pair`). |
| [Ramification.lean](Ramification.lean) | **Mass as ramification.** D = Σ eᵢ(∂ᵢ + Aᵢ) in space on a wave k, with Aᵢ = a σᵢ in SU(2). The numbers λ of D satisfy ((λ − a)² − k²)((λ + a)² − (k² + m²)) = 0 with m = 2a, for a wave in any direction (`det_D`). The second factor is a true extension of the field of functions of k² (`irreducible_E`), ramified at k² = −m² and nowhere else (`ramified_iff`), and at k² = 0 exactly when the parts of A commute (`ramified_at_zero_iff_commute`). At the ramified point the mixed block is not 0 and its square is 0 (`no_rotation`). Frobenius at p multiplies the root by the sign of k² + m² at p (`frobenius_root`). The first factor is 0 at k² = a² (`zero_iff`). |
| [OneOperator.lean](OneOperator.lean) | In finite dimensions, \|Dψ\|² = \|dψ\|² + \|δψ\|² + 2 Re⟨Fψ, ψ⟩. With F = 0, the solutions of Dψ = 0 and the algebraic classes (closed up to coboundaries) are the same space, and a map that commutes with d acts on both. |
| [Ring.lean](Ring.lean) | On a ring: a wave is unchanged by one turn exactly when its frequency is a whole number; its energy is (2πk)²; the integral of dX/X for the character k over the path that winds n times is 2πI k n; the sum over characters with their energies equals the sum over cocharacters (Poisson); the poles of 1/(1 − X) at the characters sum to its expansion in waves, with the case 3.15335. |
| [GaugeField.lean](GaugeField.lean) | For any d₀ and any gauge field a, in finite dimensions: F = (d₀a + ad₀) + aa; the levels of D do not depend on the gauge; levels away from zero come in pairs; the number of solutions minus that of its mirror is the same whole number for every a, with F zero or not. |
| [Lattice.lean](Lattice.lean) | For any lattice in an inner product space of any finite dimension: the dual lattice exists, the pairing of a character and a cocharacter is a whole number, and the sum of f over the cocharacters equals the sum of its Fourier transform over the characters (Poisson). |
| [LatticeHeat.lean](LatticeHeat.lean) | The same with energies: the characters m, each damped by (2π)²‖m‖², against Gaussians in the lengths ‖x + n‖ of the closed paths. |
| [Harmonic.lean](Harmonic.lean) | The same with a function P riding on both lattices, P = Σ q ℓᵏ with each ℓ a linear form of square zero, so that ∇²P = 0. The Fourier transform hands P back times (−4πi t)ᵏ. Cases: the product of the three roots of SU(3), and (x + iy)ᵏ on the square. |
| [Gaussian.lean](Gaussian.lean) | On Z[i], the whole numbers a + bi: with A(n) the sum of z⁴ over the numbers of norm n and a(n) = A(n)/4, a(mn) = a(m)a(n) for coprime m and n. Frobenius x → xᵖ sends i to −i at p = 3 modulo 4, where a(p) = 0, and keeps i at p = 1, where p = ππ̄ and a(p) = π⁴ + π̄⁴. |
| [Square.lean](Square.lean) | **The two sides joined.** For f(t) = Σ z⁴ exp(−2πt\|z\|²) over Z[i]: f(1/(4t)) = (2t)⁵ f(t), and the coefficients of the same f are the A(n) above (`one_operator_two_sides`). |
| [AnyDimension.lean](AnyDimension.lean) | D = ∇ + A in N dimensions, with A in any finite group G and any curvature: the fields of a gauge-invariant set, with one more component g whose closed words with all the others are the identity, number \|G\| times the gauge classes of the set. Without curvature, the fields in N + 1 dimensions number \|G\| times the gauge classes in N. |
| [Labels.lean](Labels.lean) | For every finite group G: the triples of steps X, Y, Z whose three closed words XYX⁻¹Y⁻¹, XZX⁻¹Z⁻¹, YZY⁻¹Z⁻¹ are all the identity number \|G\| times the labels, where a label is a class of G with a class of the elements that commute with it. A finite group has as many characters as classes, so the second class counts characters (this step is standard and is not in the Lean file). |

The theorems are those of Hodge, Poisson and Hecke, the ring through Mathlib's own Poisson summation and cotangent series. Poisson summation in several dimensions is
proved here from Mathlib's Fourier series on the torus.

```sh
lake exe cache get && lake build     # needs elan; Mathlib takes about 8 GB
```
