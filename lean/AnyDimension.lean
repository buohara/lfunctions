import Mathlib.GroupTheory.GroupAction.Quotient
import Mathlib.GroupTheory.GroupAction.ConjAct
import Mathlib.GroupTheory.GroupAction.SubMulAction
import Mathlib.GroupTheory.Commutator.Basic
import Mathlib.Tactic

/-!
# `D = ∇ + A` in any number of dimensions, with `A` in any finite group

A field in the dimensions `ι` is a step `X i` in `G` for each `i : ι`.  A gauge choice `g` acts on all steps at once,
`X i ↦ g X i g⁻¹`, and the curvature is the family of closed words `⁅X i, X j⁆`.
-/

open scoped commutatorElement

namespace AnyDimension

variable (G ι : Type*) [Group G]

/-- Any gauge-invariant set of fields; the curvature is free. -/
abbrev Fields := SubMulAction (ConjAct G) (ι → G)

variable {G ι}

/-- The gauge classes of the fields in `S`. -/
abbrev GaugeClass (S : Fields G ι) := MulAction.orbitRel.Quotient (ConjAct G) S

/-- A field of `S` with one more step `g`, such that every closed word that contains `g` is the identity. -/
abbrev Static (S : Fields G ι) := {t : G × S // ∀ i, ⁅t.1, t.2.1 i⁆ = 1}

lemma fixed_iff (S : Fields G ι) (g : G) (X : S) :
    ConjAct.toConjAct g • X = X ↔ ∀ i, ⁅g, X.1 i⁆ = 1 := by
  rw [Subtype.ext_iff, funext_iff]
  refine forall_congr' fun i => ?_
  rw [commutatorElement_eq_one_iff_mul_comm, SubMulAction.val_smul, Pi.smul_apply, ConjAct.toConjAct_smul,
    mul_inv_eq_iff_eq_mul]

variable [Finite G] [Finite ι]

/-- **Any dimension, any finite group, any curvature.**  The fields of `S` with one more component that carries no
curvature number the order of the group times the gauge classes of `S`. -/
theorem card_static (S : Fields G ι) : Nat.card (Static S) = Nat.card G * Nat.card (GaugeClass S) := by
  classical
  have := Fintype.ofFinite G
  have := Fintype.ofFinite ι
  have : Fintype (ConjAct G) := inferInstanceAs (Fintype G)
  have := Fintype.ofFinite S
  have := Fintype.ofFinite (GaugeClass S)
  have h := MulAction.sum_card_fixedBy_eq_card_orbits_mul_card_group (ConjAct G) S
  have e : Static S ≃ Σ g : ConjAct G, MulAction.fixedBy S g :=
    { toFun := fun t => ⟨ConjAct.toConjAct t.1.1, t.1.2, (fixed_iff S _ _).2 t.2⟩
      invFun := fun s => ⟨(ConjAct.ofConjAct s.1, s.2.1), (fixed_iff S _ _).1 s.2.2⟩
      left_inv := fun _ => rfl
      right_inv := fun _ => rfl }
  rw [Nat.card_congr e, Nat.card_eq_fintype_card, Fintype.card_sigma, h, mul_comm,
    Nat.card_congr (ConjAct.toConjAct (G := G)).toEquiv, Nat.card_eq_fintype_card, Nat.card_eq_fintype_card]

/-- The fields without curvature. -/
def flat (G ι : Type*) [Group G] : Fields G ι where
  carrier := {X | ∀ i j, ⁅X i, X j⁆ = 1}
  smul_mem' g X hX i j := by
    have h := commutatorElement_eq_one_iff_mul_comm.1 (hX i j)
    rw [commutatorElement_eq_one_iff_mul_comm]
    simp only [Pi.smul_apply, ← smul_mul', h]

/-- **`N + 1` dimensions without curvature**: `|G|` times the gauge classes in `N` dimensions. -/
theorem card_flat_succ (G : Type*) [Group G] [Finite G] (N : ℕ) :
    Nat.card (flat G (Fin (N + 1))) = Nat.card G * Nat.card (GaugeClass (flat G (Fin N))) := by
  rw [← card_static]
  refine Nat.card_congr
    { toFun := fun X => ⟨(X.1 0, ⟨fun i => X.1 i.succ, fun i j => X.2 i.succ j.succ⟩), fun i => X.2 0 i.succ⟩
      invFun := fun t => ⟨Fin.cons t.1.1 t.1.2.1, fun i j => ?_⟩
      left_inv := fun X => Subtype.ext (Fin.cons_self_tail X.1)
      right_inv := fun t => rfl }
  refine Fin.cases ?_ (fun i => ?_) i <;> refine Fin.cases ?_ (fun j => ?_) j
  · simp
  · simpa using t.2 j
  · rw [commutatorElement_eq_one_iff_mul_comm]
    simpa using (commutatorElement_eq_one_iff_mul_comm.1 (t.2 i)).symm
  · simpa using t.1.2.2 i j

end AnyDimension
