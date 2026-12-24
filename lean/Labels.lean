import Mathlib.GroupTheory.GroupAction.CardCommute
import Mathlib.GroupTheory.GroupAction.Quotient
import Mathlib.GroupTheory.Rank
import Mathlib.GroupTheory.Commutator.Basic
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Tactic

/-!
# The labels of three components without field, for every finite group

`X, Y, Z` are the steps along three components of `D`, with values in a finite group `G`.  Without field the three
closed words are the identity, so the steps commute in pairs.  A label is a class of `G` together with a class of
the subgroup of elements that commute with a representative of it.
-/

open Subgroup
open scoped commutatorElement

namespace Labels

variable (G : Type*) [Group G]

/-- Three steps whose closed words `X Y X⁻¹ Y⁻¹`, `X Z X⁻¹ Z⁻¹`, `Y Z Y⁻¹ Z⁻¹` are all the identity. -/
abbrev Flat := {t : G × G × G // ⁅t.1, t.2.1⁆ = 1 ∧ ⁅t.1, t.2.2⁆ = 1 ∧ ⁅t.2.1, t.2.2⁆ = 1}

/-- A class of `G` with a class of the elements that commute with it. -/
abbrev Label := Σ c : ConjClasses G, ConjClasses (centralizer {Quotient.out c})

variable {G}

/-- The number of classes among the elements that commute with `x`. -/
noncomputable def k (x : G) : ℕ := Nat.card (ConjClasses (centralizer {x}))

lemma card_classes_congr {H K : Type*} [Group H] [Group K] (e : H ≃* K) :
    Nat.card (ConjClasses H) = Nat.card (ConjClasses K) := by
  refine Nat.card_congr ⟨ConjClasses.map e.toMonoidHom, ConjClasses.map e.symm.toMonoidHom, ?_, ?_⟩
  · rintro ⟨a⟩; exact congrArg ConjClasses.mk (by simp)
  · rintro ⟨a⟩; exact congrArg ConjClasses.mk (by simp)

/-- Elements of one class have the same commuting elements up to a change of gauge. -/
lemma exists_centralizer_equiv {x y : G} (h : IsConj x y) :
    Nonempty (centralizer {x} ≃* centralizer {y}) := by
  obtain ⟨g, rfl⟩ := isConj_iff.1 h
  have : (centralizer {x}).map (MulAut.conj g).toMonoidHom = centralizer {g * x * g⁻¹} := by
    ext z
    simp only [mem_map, mem_centralizer_singleton_iff, MulEquiv.coe_toMonoidHom, MulAut.conj_apply]
    constructor
    · rintro ⟨w, hw, rfl⟩
      calc g * w * g⁻¹ * (g * x * g⁻¹) = g * (w * x) * g⁻¹ := by group
        _ = g * (x * w) * g⁻¹ := by rw [hw]
        _ = _ := by group
    · intro hz
      refine ⟨g⁻¹ * z * g, ?_, by group⟩
      calc g⁻¹ * z * g * x = g⁻¹ * (z * (g * x * g⁻¹)) * g := by group
        _ = g⁻¹ * (g * x * g⁻¹ * z) * g := by rw [hz]
        _ = _ := by group
  exact ⟨((MulAut.conj g).subgroupMap _).trans (MulEquiv.subgroupCongr this)⟩

lemma k_congr {x y : G} (h : IsConj x y) : k x = k y :=
  card_classes_congr (exists_centralizer_equiv h).some

lemma centralizer_card_congr {x y : G} (h : IsConj x y) :
    Nat.card (centralizer {x}) = Nat.card (centralizer {y}) :=
  Nat.card_congr (exists_centralizer_equiv h).some.toEquiv

/-- Fixing `X` leaves a commuting pair among the elements that commute with `X`. -/
def flatEquiv : Flat G ≃ Σ x : G, {p : centralizer {x} × centralizer {x} // Commute p.1 p.2} where
  toFun t := ⟨t.1.1, ⟨⟨t.1.2.1, mem_centralizer_singleton_iff.2
      (commutatorElement_eq_one_iff_mul_comm.1 t.2.1).symm⟩, ⟨t.1.2.2, mem_centralizer_singleton_iff.2
      (commutatorElement_eq_one_iff_mul_comm.1 t.2.2.1).symm⟩⟩,
      Subtype.ext (commutatorElement_eq_one_iff_mul_comm.1 t.2.2.2)⟩
  invFun s := ⟨(s.1, s.2.1.1, s.2.1.2),
    commutatorElement_eq_one_iff_mul_comm.2 (mem_centralizer_singleton_iff.1 s.2.1.1.2).symm,
    commutatorElement_eq_one_iff_mul_comm.2 (mem_centralizer_singleton_iff.1 s.2.1.2.2).symm,
    commutatorElement_eq_one_iff_mul_comm.2 (congrArg Subtype.val s.2.2)⟩
  left_inv _ := rfl
  right_inv _ := rfl

variable [Finite G]

/-- The size of a class times the number of elements that commute with `x` is the size of the group. -/
lemma class_mul_centralizer (x : G) :
    Nat.card {y : G // ConjClasses.mk y = ConjClasses.mk x} * Nat.card (centralizer {x}) = Nat.card G := by
  classical
  have := Fintype.ofFinite G
  rw [nat_card_centralizer_nat_card_stabilizer]
  have h := MulAction.card_orbit_mul_card_stabilizer_eq_card_group (ConjAct G) x
  rw [← Nat.card_eq_fintype_card, ← Nat.card_eq_fintype_card, ← Nat.card_eq_fintype_card] at h
  have h2 : Nat.card {y : G // ConjClasses.mk y = ConjClasses.mk x} = Nat.card (MulAction.orbit (ConjAct G) x) := by
    refine Nat.card_congr (Equiv.subtypeEquivRight fun y => ?_)
    rw [ConjClasses.mk_eq_mk_iff_isConj, ConjAct.mem_orbit_conjAct]
  rw [h2, h]; exact Nat.card_congr ConjAct.ofConjAct.toEquiv

variable (G)

/-- **Three components without field.**  For every finite group, the number of triples of steps whose closed words
are all the identity is the order of the group times the number of labels. -/
theorem card_flat : Nat.card (Flat G) = Nat.card G * Nat.card (Label G) := by
  classical
  have := Fintype.ofFinite G
  have := Fintype.ofFinite (ConjClasses G)
  rw [Nat.card_congr flatEquiv, Nat.card_sigma, Nat.card_sigma, Finset.mul_sum]
  simp_rw [card_comm_eq_card_conjClasses_mul_card]
  rw [← Finset.sum_fiberwise Finset.univ (ConjClasses.mk : G → ConjClasses G)]
  refine Finset.sum_congr rfl fun c _ => ?_
  have hc : ConjClasses.mk (Quotient.out c) = c := Quotient.out_eq c
  have hf : ∀ x ∈ Finset.univ.filter (fun x : G => ConjClasses.mk x = c),
      Nat.card (ConjClasses (centralizer {x})) * Nat.card (centralizer {x}) =
        k (Quotient.out c) * Nat.card (centralizer {Quotient.out c}) := by
    intro x hx
    have h : IsConj x (Quotient.out c) :=
      ConjClasses.mk_eq_mk_iff_isConj.1 ((Finset.mem_filter.1 hx).2.trans hc.symm)
    rw [← k_congr h, ← centralizer_card_congr h, k]
  rw [Finset.sum_congr rfl hf, Finset.sum_const, smul_eq_mul]
  have h := class_mul_centralizer (Quotient.out c)
  rw [hc, Nat.card_eq_fintype_card, Fintype.card_subtype] at h
  rw [← h, k]; ring

end Labels
