import Mathlib.GroupTheory.CommutingProbability
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Tactic

/-!
# One residue on a closed surface

A closed surface is cut into faces.  Every edge has two sides, `e` and `flip e`, and each side lies on the boundary of one face.
A field `U` gives each side an element of a group `G`, with `U (flip e) = (U e)⁻¹`.  The boundary sum of a face is the product of `U`
round its boundary, and its value is the residue of the face.
-/

open Matrix

namespace OneResidue

/-- A closed oriented surface: the sides of the edges in pairs, and the boundary of each face as a closed word in the sides. -/
structure Surface (E F : Type*) [DecidableEq E] [Fintype F] where
  flip : E → E
  flip_flip : ∀ e, flip (flip e) = e
  flip_ne : ∀ e, flip e ≠ e
  word : F → List E
  once : ∀ e, ∑ f, (word f).count e = 1

variable {E F G : Type*} [DecidableEq E] [Fintype E] [Fintype F]

/-- A field on the surface with values in `G`. -/
structure Field [Group G] (S : Surface E F) where
  U : E → G
  flip : ∀ e, U (S.flip e) = (U e)⁻¹

/-- The boundary sum of a face. -/
def Field.residue [Group G] {S : Surface E F} (A : Field (G := G) S) (f : F) : G := ((S.word f).map A.U).prod

/-- **Cauchy**: when `G` commutes, the residues of all the faces cancel. -/
theorem cauchy [CommGroup G] {S : Surface E F} (A : Field (G := G) S) : ∏ f, A.residue f = 1 := by
  have h1 : ∀ f, A.residue f = ∏ e, A.U e ^ (S.word f).count e := fun f => by
    rw [Field.residue, Finset.prod_list_map_count]
    refine Finset.prod_subset (Finset.subset_univ _) fun e _ he => ?_
    rw [List.count_eq_zero.2 (by simpa using he), pow_zero]
  simp_rw [h1]
  rw [Finset.prod_comm]
  have h2 : ∀ e, ∏ f, A.U e ^ (S.word f).count e = A.U e := fun e => by
    rw [Finset.prod_pow_eq_pow_sum, S.once, pow_one]
  simp_rw [h2]
  exact Finset.prod_involution (fun e _ => S.flip e) (fun e _ => by rw [A.flip, mul_inv_cancel])
    (fun e _ _ => S.flip_ne e) (fun e _ => Finset.mem_univ _) (fun e _ => S.flip_flip e)

/-- **When `G` commutes, a single residue on a closed surface is the identity.** -/
theorem single_residue [Group G] (hG : ∀ a b : G, a * b = b * a) {S : Surface E F} (A : Field (G := G) S) (f₀ : F)
    (h : ∀ f, f ≠ f₀ → A.residue f = 1) : A.residue f₀ = 1 := by
  let _ : CommGroup G := { ‹Group G› with mul_comm := hG }
  have h1 := cauchy (G := G) (S := S) ⟨A.U, A.flip⟩
  rw [Fintype.prod_eq_single f₀ h] at h1
  exact h1

/-- The torus with one face: two edges, and the boundary `a b a⁻¹ b⁻¹`. -/
def torus : Surface (Bool × Bool) Unit where
  flip e := (e.1, !e.2)
  flip_flip := by decide
  flip_ne := by decide
  word _ := [(false, false), (true, false), (false, true), (true, true)]
  once := by decide

/-- The field on the torus with `a` and `b` on its two cycles. -/
def onTorus [Group G] (a b : G) : Field (G := G) torus where
  U e := if e.2 then (if e.1 then b else a)⁻¹ else if e.1 then b else a
  flip := by rintro ⟨_ | _, _ | _⟩ <;> simp [torus]

/-- The residue of the one face is the closed word of `a` and `b`. -/
theorem residue_onTorus [Group G] (a b : G) : (onTorus a b).residue () = a * b * a⁻¹ * b⁻¹ := by
  simp [Field.residue, torus, onTorus, mul_assoc]

/-- **The residue is the identity exactly when `a` and `b` commute.** -/
theorem residue_eq_one_iff [Group G] (a b : G) : (onTorus a b).residue () = 1 ↔ a * b = b * a := by
  rw [residue_onTorus, mul_inv_eq_one, mul_inv_eq_iff_eq_mul]

/-- **A group commutes exactly when no closed surface carries a single residue.** -/
theorem commutes_iff [Group G] : (∀ a b : G, a * b = b * a) ↔
    ∀ (E F : Type) [DecidableEq E] [Fintype E] [Fintype F] (S : Surface E F) (A : Field (G := G) S) (f₀ : F),
      (∀ f, f ≠ f₀ → A.residue f = 1) → A.residue f₀ = 1 := by
  constructor
  · intro hG E F _ _ _ S A f₀ h
    exact single_residue hG A f₀ h
  · intro h a b
    exact (residue_eq_one_iff a b).1 (h _ _ torus (onTorus a b) () fun f hf => absurd rfl hf)

/-! ### How often, and how much -/

/-- The fields on the torus without a residue number `|G|` times the number of classes of `G`. -/
theorem card_without_residue [Group G] :
    Nat.card { p : G × G // (onTorus p.1 p.2).residue () = 1 } = Nat.card (ConjClasses G) * Nat.card G := by
  rw [← card_comm_eq_card_conjClasses_mul_card]
  exact Nat.card_congr (Equiv.subtypeEquivRight fun p => residue_eq_one_iff p.1 p.2)

section Character

variable {k n : Type*} [_root_.Field k] [CharZero k] [Fintype n] [DecidableEq n] [Nonempty n] [Group G] [Fintype G]
  {ρ : G →* Matrix n n k} (hS : ∀ M : Matrix n n k, (∀ g, ρ g * M = M * ρ g) → ∃ c : k, M = c • 1)
include hS

/-- The mean over all frames keeps one number: `Σ ρ(a) M ρ(a⁻¹) = (|G| / d) χ(M)`. -/
theorem mean_over_frames (M : Matrix n n k) :
    ∑ a, ρ a * M * ρ a⁻¹ = ((Fintype.card G : k) / Fintype.card n * M.trace) • (1 : Matrix n n k) := by
  have hn : (Fintype.card n : k) ≠ 0 := by exact_mod_cast Fintype.card_ne_zero
  obtain ⟨c, hc⟩ := hS (∑ a, ρ a * M * ρ a⁻¹) fun g => by
    rw [Finset.mul_sum, Finset.sum_mul]
    refine Fintype.sum_equiv (Equiv.mulLeft g) _ _ fun a => ?_
    have e : ρ (g * a)⁻¹ * ρ g = ρ a⁻¹ := by rw [← map_mul]; congr 1; group
    rw [Equiv.coe_mulLeft, Matrix.mul_assoc _ (ρ (g * a)⁻¹), e, map_mul]
    simp only [Matrix.mul_assoc]
  have ht : (∑ a, ρ a * M * ρ a⁻¹).trace = Fintype.card G * M.trace := by
    rw [Matrix.trace_sum]
    have : ∀ a, (ρ a * M * ρ a⁻¹).trace = M.trace := fun a => by
      rw [Matrix.trace_mul_comm, ← Matrix.mul_assoc, ← map_mul, inv_mul_cancel, map_one, Matrix.one_mul]
    simp [this]
  rw [hc, Matrix.trace_smul, Matrix.trace_one, smul_eq_mul] at ht
  rw [hc]; congr 1; field_simp; linear_combination ht

/-- The character has length 1 on the group. -/
theorem character_length : ∑ b, (ρ b).trace * (ρ b⁻¹).trace = Fintype.card G := by
  have hn : (Fintype.card n : k) ≠ 0 := by exact_mod_cast Fintype.card_ne_zero
  have h : ∀ i j, ∑ b, ρ b i i * ρ b⁻¹ j j = if i = j then (Fintype.card G : k) / Fintype.card n else 0 := by
    intro i j
    have e := congrFun (congrFun (mean_over_frames hS (Matrix.single i j (1 : k))) i) j
    rw [Matrix.sum_apply] at e
    have e1 : ∀ b, (ρ b * Matrix.single i j (1 : k) * ρ b⁻¹) i j = ρ b i i * ρ b⁻¹ j j := fun b => by
      simp [Matrix.mul_apply, Matrix.single_apply, Finset.sum_ite_eq, ite_and]
    simp_rw [e1] at e
    rw [e]
    by_cases hij : i = j
    · subst hij; simp
    · simp [hij]
  simp only [Matrix.trace, Matrix.diag_apply, Finset.sum_mul_sum]
  rw [Finset.sum_comm]
  simp_rw [Finset.sum_comm (s := (Finset.univ : Finset G)), h]
  simp only [Finset.sum_ite_eq, Finset.mem_univ, ite_true, Finset.sum_const, Finset.card_univ, nsmul_eq_mul]
  field_simp

/-- **What a character reads in the residue.**  Over all pairs `(a, b)`, the mean of `χ(a b a⁻¹ b⁻¹)` is `1/d`, with `d = χ(1)`. -/
theorem mean_residue :
    (∑ a, ∑ b, (ρ ((onTorus a b).residue ())).trace) / (Fintype.card G : k) ^ 2 = 1 / Fintype.card n := by
  have hn : (Fintype.card n : k) ≠ 0 := by exact_mod_cast Fintype.card_ne_zero
  have hg : (Fintype.card G : k) ≠ 0 := by exact_mod_cast Fintype.card_ne_zero
  have h : ∀ b, ∑ a, (ρ ((onTorus a b).residue ())).trace =
      (Fintype.card G : k) / Fintype.card n * ((ρ b).trace * (ρ b⁻¹).trace) := fun b => by
    simp_rw [residue_onTorus, map_mul]
    rw [← Matrix.trace_sum, ← Finset.sum_mul, mean_over_frames hS, Matrix.smul_mul, Matrix.one_mul, Matrix.trace_smul,
      smul_eq_mul, mul_assoc]
  rw [Finset.sum_comm]
  simp_rw [h]
  rw [← Finset.mul_sum, character_length hS]
  field_simp

end Character

end OneResidue
