# One Operator, Two Sides: Lean Proofs

The derivative is D = d + δ, the coboundary plus the boundary, and F = d∘d is the field.

| File | Statement |
|---|---|
| [OneOperator.lean](OneOperator.lean) | In finite dimensions, \|Dψ\|² = \|dψ\|² + \|δψ\|² + 2 Re⟨Fψ, ψ⟩. With F = 0, the solutions of Dψ = 0 and the algebraic classes (closed up to coboundaries) are the same space, and a map that commutes with d acts on both. |
| [Ring.lean](Ring.lean) | On a ring: a wave is unchanged by one turn exactly when its frequency is a whole number; its energy is (2πk)²; the integral of dX/X for the character k over the path that winds n times is 2πI k n; the sum over characters with their energies equals the sum over cocharacters (Poisson); the poles of 1/(1 − X) at the characters sum to its expansion in waves, with the case 3.15335. |
| [GaugeField.lean](GaugeField.lean) | For any d₀ and any gauge field a, in finite dimensions: F = (d₀a + ad₀) + aa; the levels of D do not depend on the gauge; levels away from zero come in pairs; the number of solutions minus that of its mirror is the same whole number for every a, with F zero or not. |

The theorems are Hodge's and Poisson's, the second through Mathlib's own Poisson summation and cotangent series.

```sh
lake exe cache get && lake build     # needs elan; Mathlib takes about 8 GB
```
