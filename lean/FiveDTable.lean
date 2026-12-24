import Mathlib.Tactic

/-!
# The commutators of the turns of five directions

The ten turns `(i, j)`, `i < j`, of five directions, and the whole numbers `f_abc` in `[X_a, X_b] = i Σ f_abc X_c`.  The four facts are checked by the kernel
on the whole table (about 25 seconds), which is why the table has a file of its own.
-/

open Finset

namespace FiveD

/-- The ten pairs. -/
def P : Fin 10 → Fin 5 × Fin 5 := ![(0,1),(1,2),(0,2),(3,4),(0,3),(1,3),(2,3),(0,4),(1,4),(2,4)]
/-- 1 on the diagonal. -/
def d (i j : Fin 5) : ℤ := if i = j then 1 else 0
/-- The coefficient of turn `c` in the turn `(p, q)`. -/
def co (p q : Fin 5) (c : Fin 10) : ℤ := d p (P c).1 * d q (P c).2 - d p (P c).2 * d q (P c).1
/-- The commutators. -/
def fz (a b c : Fin 10) : ℤ := d (P a).2 (P b).1 * co (P a).1 (P b).2 c - d (P a).1 (P b).1 * co (P a).2 (P b).2 c - d (P a).2 (P b).2 * co (P a).1 (P b).1 c + d (P a).1 (P b).2 * co (P a).2 (P b).1 c
theorem fz_cyc : ∀ a b c, fz a b c = fz b c a := by decide +kernel
theorem fz_anti : ∀ a b c, fz a b c = -fz b a c := by decide +kernel
theorem fz_sum : ∑ a, ∑ b, ∑ c, fz a b c ^ 2 = 60 := by decide +kernel
theorem fz_jacobi : ∀ a b c d, ∑ s, (fz a b s * fz s c d + fz b c s * fz s a d + fz c a s * fz s b d) = 0 := by decide +kernel

end FiveD
