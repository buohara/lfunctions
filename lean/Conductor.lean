import OneResidue
import Mathlib.Analysis.Normed.Module.FiniteDimension
import Mathlib.FieldTheory.Galois.Abelian
import Mathlib.FieldTheory.IsAlgClosed.Basic
import Mathlib.GroupTheory.Abelianization.Defs
import Mathlib.GroupTheory.FiniteAbelian.Duality
import Mathlib.LinearAlgebra.Eigenspace.Triangularizable
import Mathlib.LinearAlgebra.Transvection.Basic
import Mathlib.RepresentationTheory.Irreducible
import Mathlib.RingTheory.RootsOfUnity.AlgebraicallyClosed
import Mathlib.Tactic

/-!
# The conductor at a single ramified point

`G` acts on the solutions `V` of `D ψ = 0` through `ρ`.  The residue `g` at a point sends each solution to `ρ g` of itself, and the
conductor at the point is the number of independent solutions that `g` changes: the dimension of the range of `ρ g - 1`.
With one ramified point on a surface with two cycles `a` and `b`, `g = a b a⁻¹ b⁻¹`.  The conductor is then 0 when `V` has dimension 1
and at least 2 otherwise.
-/

open Module LinearMap

namespace Conductor

variable {k V : Type*} [Field k] [AddCommGroup V] [Module k V]

/-! ### Two maps with no common invariant subspace -/

/-- `A` and `B` keep no subspace in common, besides 0 and the whole. -/
def NoCommon (A B : End k V) : Prop :=
  ∀ W : Submodule k V, (∀ v ∈ W, A v ∈ W) → (∀ v ∈ W, B v ∈ W) → W = ⊥ ∨ W = ⊤

variable [FiniteDimensional k V] [IsAlgClosed k]

/-- **The rank of `AB - BA` is never 1** (Guralnick, 1979). -/
theorem rank_ne_one {A B : End k V} (h : NoCommon A B) : finrank k (range (A * B - B * A)) ≠ 1 := by
  intro h1
  have hC : A * B - B * A ≠ 0 := by
    intro h0; rw [h0, range_zero, finrank_bot] at h1; exact zero_ne_one h1
  have : Nontrivial V := by
    by_contra hn; rw [not_nontrivial_iff_subsingleton] at hn
    exact hC (LinearMap.ext fun v => Subsingleton.elim _ _)
  obtain ⟨c, hc⟩ := End.exists_eigenvalue A
  obtain ⟨A', hA'⟩ : ∃ A' : End k V, A' = A - c • 1 := ⟨_, rfl⟩
  have hA : ∀ v, A v = A' v + c • v := fun v => by simp [hA']
  have hCA : ∀ v, (A * B - B * A) v = A' (B v) - B (A' v) := fun v => by simp [hA]
  have hker : ker A' ≠ ⊥ := by
    obtain ⟨v, hv⟩ := hc.exists_hasEigenvector
    intro h0
    have : v ∈ ker A' := by rw [mem_ker, hA']; simp [hv.apply_eq_smul]
    rw [h0] at this; exact hv.2 ((Submodule.mem_bot k).1 this)
  have hne : A' ≠ 0 := by
    intro h0; apply hC; ext v; rw [hCA, h0]; simp
  by_cases hx : ∀ x ∈ ker A', (A * B - B * A) x = 0
  · -- the kernel of `A'` is kept by both
    rcases h (ker A') (fun v hv => by rw [hA, mem_ker.1 hv, zero_add]; exact Submodule.smul_mem _ _ hv)
      (fun v hv => by
        have := hx v hv
        rw [hCA, mem_ker.1 hv, map_zero, sub_zero] at this; exact this) with h0 | h0
    · exact hker h0
    · exact hne (ker_eq_top.1 h0)
  · -- the range of `A'` is kept by both
    push Not at hx
    obtain ⟨x, hxk, hx0⟩ := hx
    have hspan := (finrank_eq_one_iff_of_ne_zero' (⟨_, mem_range_self _ x⟩ : range (A * B - B * A))
      (fun h0 => hx0 (congrArg Subtype.val h0))).1 h1
    have hCr : ∀ y, (A * B - B * A) y ∈ range A' := fun y => by
      obtain ⟨r, hr⟩ := hspan ⟨_, mem_range_self _ y⟩
      have hr' : r • (A * B - B * A) x = (A * B - B * A) y := congrArg Subtype.val hr
      rw [← hr', hCA x, mem_ker.1 hxk, map_zero, sub_zero]
      exact Submodule.smul_mem _ _ (mem_range_self _ _)
    rcases h (range A') (fun v hv => by rw [hA]; exact Submodule.add_mem _ (mem_range_self _ _) (Submodule.smul_mem _ _ hv))
      (by
        rintro _ ⟨y, rfl⟩
        have e : B (A' y) = A' (B y) - (A * B - B * A) y := by rw [hCA]; abel
        rw [e]; exact Submodule.sub_mem _ (mem_range_self _ _) (hCr y)) with h0 | h0
    · exact hne (range_eq_bot.1 h0)
    · exact hker (ker_eq_bot_iff_range_eq_top.2 h0)

omit [IsAlgClosed k] in
/-- In dimension 1 everything commutes. -/
theorem commute_of_one (h1 : finrank k V = 1) (A B : End k V) : A * B - B * A = 0 := by
  obtain ⟨v, -, hv⟩ := finrank_eq_one_iff'.1 h1
  obtain ⟨α, hα⟩ := hv (A v)
  obtain ⟨β, hβ⟩ := hv (B v)
  ext w
  obtain ⟨c, rfl⟩ := hv w
  simp only [LinearMap.sub_apply, mul_apply_eq_comp, map_smul, ← hα, ← hβ, LinearMap.zero_apply]
  module

/-- Two maps that commute and keep no subspace in common act on dimension 1. -/
theorem one_of_commute [Nontrivial V] {A B : End k V} (h : NoCommon A B) (h0 : A * B - B * A = 0) : finrank k V = 1 := by
  have hAB : ∀ v, A (B v) = B (A v) := fun v => sub_eq_zero.1 (by simpa using LinearMap.congr_fun h0 v)
  obtain ⟨α, hα⟩ := End.exists_eigenvalue A
  have hscal : ∀ v, A v = α • v := by
    rcases h (End.eigenspace A α)
      (fun v hv => by rw [End.mem_eigenspace_iff] at hv ⊢; rw [hv, map_smul, hv])
      (fun v hv => by rw [End.mem_eigenspace_iff] at hv ⊢; rw [hAB, hv, map_smul]) with h1 | h1
    · exact absurd h1 hα
    · intro v; exact End.mem_eigenspace_iff.1 (h1 ▸ Submodule.mem_top)
  obtain ⟨β, hβ⟩ := End.exists_eigenvalue B
  obtain ⟨v, hv⟩ := hβ.exists_hasEigenvector
  rcases h (Submodule.span k {v})
    (fun w hw => by rw [hscal]; exact Submodule.smul_mem _ _ hw)
    (fun w hw => by
      obtain ⟨c, rfl⟩ := Submodule.mem_span_singleton.1 hw
      rw [map_smul, hv.apply_eq_smul]
      exact Submodule.smul_mem _ _ (Submodule.smul_mem _ _ (Submodule.mem_span_singleton_self v))) with h1 | h1
  · exact absurd (Submodule.span_singleton_eq_bot.1 h1) hv.2
  · rw [← finrank_top k V, ← h1, finrank_span_singleton hv.2]

/-! ### The conductor -/

variable {G : Type*} [Group G]

/-- The number of independent solutions that `g` changes. -/
noncomputable def conductor (ρ : Representation k G V) (g : G) : ℕ := finrank k (range (ρ g - 1))

omit [IsAlgClosed k] in
/-- The solutions that change and the solutions that come back the same make up all of them. -/
theorem conductor_add_fixed (ρ : Representation k G V) (g : G) :
    conductor ρ g + finrank k (ker (ρ g - 1)) = finrank k V := finrank_range_add_finrank_ker _

omit [IsAlgClosed k] in
/-- The conductor is 0 exactly when every solution comes back the same. -/
theorem conductor_eq_zero_iff (ρ : Representation k G V) (g : G) : conductor ρ g = 0 ↔ ρ g = 1 := by
  rw [conductor, Submodule.finrank_eq_zero, range_eq_bot, sub_eq_zero]

omit [FiniteDimensional k V] [IsAlgClosed k] in
/-- The conductor of a closed word is the rank of `AB - BA`. -/
theorem conductor_word (ρ : Representation k G V) (a b : G) :
    conductor ρ (a * b * a⁻¹ * b⁻¹) = finrank k (range (ρ a * ρ b - ρ b * ρ a)) := by
  have e : ρ (a * b * a⁻¹ * b⁻¹) - 1 = (ρ a * ρ b - ρ b * ρ a) ∘ₗ ρ (a⁻¹ * b⁻¹) := by
    change _ = (ρ a * ρ b - ρ b * ρ a) * ρ (a⁻¹ * b⁻¹)
    rw [sub_mul, ← map_mul, ← map_mul, ← map_mul, ← map_mul, ← map_one ρ]
    congr 2 <;> group
  have hs : range (ρ (a⁻¹ * b⁻¹)) = ⊤ := by
    rw [range_eq_top]; intro v
    refine ⟨ρ (b * a) v, ?_⟩
    rw [← mul_apply_eq_comp, ← map_mul]
    have : a⁻¹ * b⁻¹ * (b * a) = 1 := by group
    rw [this, map_one, one_apply_eq_self]
  rw [conductor, e, range_comp_of_range_eq_top _ hs]

omit [IsAlgClosed k] in
/-- A subspace kept by `a` and `b` is kept by every word in `a`, `b` and their inverses. -/
theorem kept_by_words {ρ : Representation k G V} {a b : G} {W : Submodule k V} (ha : ∀ v ∈ W, ρ a v ∈ W)
    (hb : ∀ v ∈ W, ρ b v ∈ W) {g : G} (hg : g ∈ Subgroup.closure {a, b}) : ∀ v ∈ W, ρ g v ∈ W := by
  have hinj : ∀ g, Function.Injective (ρ g) := fun g => by
    refine Function.LeftInverse.injective (g := ρ g⁻¹) fun v => ?_
    rw [← mul_apply_eq_comp, ← map_mul, inv_mul_cancel, map_one, one_apply_eq_self]
  have hmap : ∀ g, (∀ v ∈ W, ρ g v ∈ W) → W.map (ρ g) = W := fun g hg =>
    Submodule.eq_of_le_of_finrank_eq (Submodule.map_le_iff_le_comap.2 hg)
      (LinearEquiv.finrank_eq (Submodule.equivMapOfInjective _ (hinj g) W)).symm
  have h : W.map (ρ g) = W := by
    induction hg using Subgroup.closure_induction with
    | mem x hx =>
      rcases hx with rfl | hx
      · exact hmap _ ha
      · rw [Set.mem_singleton_iff.1 hx]; exact hmap _ hb
    | one => rw [map_one]; exact Submodule.map_id W
    | mul x y _ _ hx hy =>
      rw [map_mul]; change W.map (ρ x ∘ₗ ρ y) = W; rw [Submodule.map_comp, hy, hx]
    | inv x _ hx =>
      nth_rewrite 1 [← hx]
      rw [← Submodule.map_comp]; change W.map (ρ x⁻¹ * ρ x) = W
      rw [← map_mul, inv_mul_cancel, map_one]; exact Submodule.map_id W
  intro v hv
  rw [← h]; exact Submodule.mem_map_of_mem hv

omit [FiniteDimensional k V] [IsAlgClosed k] in
/-- An irreducible `ρ` keeps no subspace besides 0 and the whole. -/
theorem bot_or_top (ρ : Representation k G V) [ρ.IsIrreducible] {W : Submodule k V} (h : ∀ g, ∀ v ∈ W, ρ g v ∈ W) :
    W = ⊥ ∨ W = ⊤ := by
  let S : Subrepresentation ρ := ⟨W, fun g v hv => h g v hv⟩
  rcases eq_bot_or_eq_top S with h | h
  · left; exact congrArg Subrepresentation.toSubmodule h
  · right; exact congrArg Subrepresentation.toSubmodule h

omit [FiniteDimensional k V] [IsAlgClosed k] in
theorem nontrivial (ρ : Representation k G V) [ρ.IsIrreducible] : Nontrivial V := by
  by_contra h; rw [not_nontrivial_iff_subsingleton] at h
  refine (bot_ne_top (α := Subrepresentation ρ)) (Subrepresentation.toSubmodule_injective ?_)
  exact Subsingleton.elim _ _

omit [IsAlgClosed k] in
/-- When `a` and `b` generate `G` and `ρ` is irreducible, `ρ a` and `ρ b` keep no subspace in common. -/
theorem noCommon {ρ : Representation k G V} [ρ.IsIrreducible] {a b : G} (hab : Subgroup.closure {a, b} = ⊤) :
    NoCommon (ρ a) (ρ b) := fun _ ha hb =>
  bot_or_top ρ fun _ => kept_by_words ha hb (by rw [hab]; trivial)

/-- The gap, for any `a` and `b` that keep no subspace in common. -/
theorem gap_of_noCommon [Nontrivial V] (ρ : Representation k G V) {a b : G} (hn : NoCommon (ρ a) (ρ b)) :
    (finrank k V = 1 ∧ conductor ρ ((OneResidue.onTorus a b).residue ()) = 0) ∨
      (2 ≤ finrank k V ∧ 2 ≤ conductor ρ ((OneResidue.onTorus a b).residue ())) := by
  have hpos : 0 < finrank k V := finrank_pos
  rw [OneResidue.residue_onTorus, conductor_word]
  by_cases h0 : ρ a * ρ b - ρ b * ρ a = 0
  · left; refine ⟨one_of_commute hn h0, ?_⟩; rw [h0, range_zero, finrank_bot]
  · right
    have h1 := rank_ne_one hn
    have h2 : finrank k (range (ρ a * ρ b - ρ b * ρ a)) ≠ 0 := by
      rw [Ne, Submodule.finrank_eq_zero, range_eq_bot]; exact h0
    have h3 : finrank k V ≠ 1 := fun h => h0 (commute_of_one h _ _)
    omega

/-- **The gap.**  One ramified point on the surface with the cycles `a` and `b`, which generate `G`, and `ρ` irreducible of dimension `d`.
Either `d = 1` and the conductor is 0, or `d ≥ 2` and the conductor is at least 2.  Any group, finite or not. -/
theorem gap (ρ : Representation k G V) [ρ.IsIrreducible] {a b : G} (hab : Subgroup.closure {a, b} = ⊤) :
    (finrank k V = 1 ∧ conductor ρ ((OneResidue.onTorus a b).residue ()) = 0) ∨
      (2 ≤ finrank k V ∧ 2 ≤ conductor ρ ((OneResidue.onTorus a b).residue ())) :=
  have := nontrivial ρ
  gap_of_noCommon ρ (noCommon hab)

omit [IsAlgClosed k] in
/-- When the commutators generate `G`, a character of dimension 1 is trivial. -/
theorem trivial_of_one (hG : commutator G = ⊤) (ρ : Representation k G V) (h1 : finrank k V = 1) (g : G) : ρ g = 1 := by
  have hg : g ∈ commutator G := by rw [hG]; trivial
  rw [commutator_eq_closure] at hg
  induction hg using Subgroup.closure_induction with
  | mem x hx =>
    obtain ⟨a, b, rfl⟩ := hx
    rw [commutatorElement_def, ← conductor_eq_zero_iff, conductor_word, commute_of_one h1, range_zero, finrank_bot]
  | one => exact map_one ρ
  | mul x y _ _ hx hy => rw [map_mul, hx, hy, mul_one]
  | inv x _ hx =>
    have : ρ x⁻¹ * ρ x = 1 := by rw [← map_mul, inv_mul_cancel, map_one]
    rwa [hx, mul_one] at this

/-- **When the commutators generate `G`, every irreducible character except the trivial one has conductor at least 2.** -/
theorem gap_of_commutators (hG : commutator G = ⊤) (ρ : Representation k G V) [ρ.IsIrreducible] (hρ : ∃ g, ρ g ≠ 1) {a b : G}
    (hab : Subgroup.closure {a, b} = ⊤) : 2 ≤ conductor ρ ((OneResidue.onTorus a b).residue ()) := by
  rcases gap ρ hab with ⟨h, -⟩ | ⟨-, h⟩
  · obtain ⟨g, hg⟩ := hρ; exact absurd (trivial_of_one hG ρ h g) hg
  · exact h

/-! ### A continuous group

Two elements never generate all of a continuous group, since their words can be listed.  The words can still come as close as one likes to every
element, and that is enough. -/

section Continuous

variable {k V G : Type*} [NontriviallyNormedField k] [CompleteSpace k] [NormedAddCommGroup V] [NormedSpace k V] [FiniteDimensional k V]
  [Group G] [TopologicalSpace G] {ρ : Representation k G V} (hρ : ∀ v, Continuous fun g => ρ g v)
include hρ

/-- **The limit step.**  A subspace kept by the elements of a dense set is kept by every element. -/
theorem kept_in_the_limit {S : Set G} (hS : Dense S) {W : Submodule k V} (h : ∀ g ∈ S, ∀ v ∈ W, ρ g v ∈ W) (g : G) :
    ∀ v ∈ W, ρ g v ∈ W := by
  intro v hv
  have hc : IsClosed { g | ρ g v ∈ W } := (Submodule.isClosed_of_finiteDimensional W).preimage (hρ v)
  have hsub : closure S ⊆ { g | ρ g v ∈ W } := closure_minimal (fun g hg => h g hg v hv) hc
  exact hsub (hS g)

/-- When the words in `a` and `b` are dense in `G` and `ρ` is irreducible, `ρ a` and `ρ b` keep no subspace in common. -/
theorem noCommon_of_dense [ρ.IsIrreducible] {a b : G} (hab : Dense (Subgroup.closure {a, b} : Set G)) :
    NoCommon (ρ a) (ρ b) := fun _ ha hb =>
  bot_or_top ρ (kept_in_the_limit hρ hab fun _ hg => kept_by_words ha hb hg)

/-- **The gap for a continuous group**, with `a` and `b` whose words are dense in `G`. -/
theorem gap_of_dense [IsAlgClosed k] [ρ.IsIrreducible] {a b : G} (hab : Dense (Subgroup.closure {a, b} : Set G)) :
    (finrank k V = 1 ∧ conductor ρ ((OneResidue.onTorus a b).residue ()) = 0) ∨
      (2 ≤ finrank k V ∧ 2 ≤ conductor ρ ((OneResidue.onTorus a b).residue ())) :=
  have := nontrivial ρ
  gap_of_noCommon ρ (noCommon_of_dense hρ hab)

omit [CompleteSpace k] in
/-- When the products of commutators are dense in `G`, a continuous character of dimension 1 is trivial. -/
theorem trivial_of_one_of_dense (hG : Dense (commutator G : Set G)) (h1 : finrank k V = 1) (g : G) : ρ g = 1 := by
  have hcomm : ∀ g ∈ commutator G, ρ g = 1 := by
    intro g hg
    rw [commutator_eq_closure] at hg
    induction hg using Subgroup.closure_induction with
    | mem x hx =>
      obtain ⟨a, b, rfl⟩ := hx
      rw [commutatorElement_def, ← conductor_eq_zero_iff, conductor_word, commute_of_one h1, range_zero, finrank_bot]
    | one => exact map_one ρ
    | mul x y _ _ hx hy => rw [map_mul, hx, hy, mul_one]
    | inv x _ hx =>
      have : ρ x⁻¹ * ρ x = 1 := by rw [← map_mul, inv_mul_cancel, map_one]
      rwa [hx, mul_one] at this
  ext v
  have hc : IsClosed { g | ρ g v = v } := isClosed_eq (hρ v) continuous_const
  have hsub : closure (commutator G : Set G) ⊆ { g | ρ g v = v } :=
    closure_minimal (fun g hg => by change ρ g v = v; rw [hcomm g hg, one_apply_eq_self]) hc
  rw [one_apply_eq_self]; exact hsub (hG g)

/-- **Every irreducible character of a continuous group except the trivial one has conductor at least 2**, when the products of commutators
are dense in `G` and so are the words in `a` and `b`. -/
theorem gap_of_commutators_of_dense [IsAlgClosed k] [ρ.IsIrreducible] (hG : Dense (commutator G : Set G)) (h : ∃ g, ρ g ≠ 1) {a b : G}
    (hab : Dense (Subgroup.closure {a, b} : Set G)) : 2 ≤ conductor ρ ((OneResidue.onTorus a b).residue ()) := by
  rcases gap_of_dense hρ hab with ⟨h1, -⟩ | ⟨-, h2⟩
  · obtain ⟨g, hg⟩ := h; exact absurd (trivial_of_one_of_dense hρ hG h1 g) hg
  · exact h2

end Continuous

/-! ### The condition on `G` -/

omit [IsAlgClosed k] in
/-- **Any number of cycles.**  A residue that is a product of commutators, and acts with finite order, never has conductor 1. -/
theorem never_one [CharZero k] (ρ : Representation k G V) {g : G} (hg : g ∈ commutator G) (hf : IsOfFinOrder (ρ g)) :
    conductor ρ g ≠ 1 := by
  intro h1
  obtain ⟨⟨v, hv⟩, hv0, hspan⟩ := finrank_eq_one_iff'.1 h1
  have hv0' : v ≠ 0 := fun h => hv0 (Subtype.ext h)
  have hx : ∀ x, ∃ c : k, c • v = ρ g x - x := fun x => by
    obtain ⟨c, hc⟩ := hspan ⟨(ρ g - 1) x, mem_range_self _ x⟩
    exact ⟨c, by simpa using congrArg Subtype.val hc⟩
  choose f hfx using hx
  let φ : Dual k V :=
    { toFun := f
      map_add' := fun x y => smul_left_injective k hv0' (by
        change f (x + y) • v = (f x + f y) • v
        rw [add_smul, hfx, hfx, hfx, map_add]; abel)
      map_smul' := fun c x => smul_left_injective k hv0' (by
        change f (c • x) • v = (c * f x) • v
        rw [mul_smul, hfx, hfx, map_smul, smul_sub]) }
  have hT : ρ g = LinearMap.transvection φ v := by
    ext x; rw [LinearMap.transvection.apply]; change ρ g x = x + f x • v; rw [hfx]; abel
  have hdet : LinearMap.det (ρ g) = 1 := by
    have h := Group.Abelianization.commutator_le_ker ((Units.map (LinearMap.det (M := V) (A := k))).comp ρ.toHomUnits) hg
    simpa using congrArg Units.val (MonoidHom.mem_ker.1 h)
  have hφ : φ v = 0 := by rw [hT, LinearMap.transvection.det] at hdet; simpa using hdet
  have hpow : ∀ m : ℕ, ∀ x, (ρ g ^ m) x = x + ((m : k) * φ x) • v := by
    intro m
    induction m with
    | zero => intro x; simp
    | succ m ih =>
      intro x
      rw [pow_succ, mul_apply_eq_comp, ih, hT, LinearMap.transvection.apply, map_add, map_smul, hφ]
      push_cast; module
  obtain ⟨m, hm, hm1⟩ := isOfFinOrder_iff_pow_eq_one.1 hf
  have hφ0 : ∀ x, φ x = 0 := fun x => by
    have := hpow m x
    rw [hm1, one_apply_eq_self, left_eq_add, smul_eq_zero, mul_eq_zero] at this
    rcases this with (h | h) | h
    · exact absurd (Nat.cast_eq_zero.1 h) hm.ne'
    · exact h
    · exact absurd h hv0'
  have : ρ g = 1 := by ext x; rw [hT, LinearMap.transvection.apply, hφ0]; simp
  rw [(conductor_eq_zero_iff ρ g).2 this] at h1
  exact zero_ne_one h1

/-- **The commutators generate a finite `G` exactly when the trivial character is the only one of dimension 1.** -/
theorem commutators_generate_iff (k : Type*) [Field k] [IsAlgClosed k] [CharZero k] [Finite G] :
    commutator G = ⊤ ↔ ∀ χ : G →* kˣ, χ = 1 := by
  constructor
  · intro h χ
    ext g
    have hg : g ∈ commutator G := by rw [h]; trivial
    exact congrArg Units.val (MonoidHom.mem_ker.1 (Group.Abelianization.commutator_le_ker χ hg))
  · intro h
    rw [eq_top_iff]
    intro g _
    rw [← Group.Abelianization.ker_of, MonoidHom.mem_ker]
    by_contra hne
    have : NeZero (Monoid.exponent (Group.Abelianization G) : k) := ⟨by exact_mod_cast Monoid.exponent_ne_zero_of_finite⟩
    obtain ⟨φ, hφ⟩ := CommGroup.exists_apply_ne_one_of_hasEnoughRootsOfUnity (Group.Abelianization G) k hne
    exact hφ (by simpa using DFunLike.congr_fun (h (φ.comp Group.Abelianization.of)) g)

/-- **On the side of the numbers**: the commutators generate the Galois group of `L` over `K` exactly when `L` contains no extension of `K`
with a commuting Galois group, other than `K`. -/
theorem no_commuting_part (K L : Type*) [Field K] [Field L] [Algebra K L] [FiniteDimensional K L] [IsGalois K L] :
    commutator (L ≃ₐ[K] L) = ⊤ ↔ ∀ F : IntermediateField K L, IsAbelianGalois K F → F = ⊥ := by
  constructor
  · intro h F hF
    have hker : (AlgEquiv.restrictNormalHom (F := K) (K₁ := L) F).ker = ⊤ := by
      rw [eq_top_iff, ← h]
      let _ : CommGroup (F ≃ₐ[K] F) := { (inferInstance : Group (F ≃ₐ[K] F)) with mul_comm := hF.toIsMulCommutative.is_comm.comm }
      exact Group.Abelianization.commutator_le_ker (AlgEquiv.restrictNormalHom (F := K) (K₁ := L) F)
    rw [IntermediateField.restrictNormalHom_ker] at hker
    rw [← IsGalois.fixedField_fixingSubgroup F, hker, IsGalois.fixedField_top]
  · intro h
    let F := IntermediateField.fixedField (commutator (L ≃ₐ[K] L))
    have hF : IsAbelianGalois K F :=
      { (inferInstance : IsGalois K F) with
        is_comm := ⟨fun σ τ => by
          obtain ⟨s, rfl⟩ := AlgEquiv.restrictNormalHom_surjective (F := K) (K₁ := F) L σ
          obtain ⟨t, rfl⟩ := AlgEquiv.restrictNormalHom_surjective (F := K) (K₁ := F) L τ
          rw [← map_mul, ← map_mul, ← mul_inv_eq_one, ← map_inv, ← map_mul, ← MonoidHom.mem_ker,
            IntermediateField.restrictNormalHom_ker, IntermediateField.fixingSubgroup_fixedField]
          have h1 := Subgroup.commutator_mem_commutator (Subgroup.mem_top s) (Subgroup.mem_top t)
          rw [commutatorElement_def] at h1
          have h2 : s * t * (t * s)⁻¹ = s * t * s⁻¹ * t⁻¹ := by group
          rw [h2]; exact h1⟩ }
    have h0 := h F hF
    rw [← IntermediateField.fixingSubgroup_fixedField (commutator (L ≃ₐ[K] L))]
    change F.fixingSubgroup = ⊤
    rw [h0, IntermediateField.fixingSubgroup_bot]

/-! ### The doublet of the quaternions -/

omit [IsAlgClosed k] in
/-- The doublet with `i = (r, 0; 0, -r)`, `j = (0, 1; -1, 0)` and `r² = -1`.  Both solutions change: the conductor is 2. -/
theorem quaternion_doublet (h2 : (2 : k) ≠ 0) (ρ : Representation k G (Fin 2 → k)) {a b : G} {r : k} (hr : r ^ 2 = -1)
    (ha : ρ a = Matrix.toLin' !![r, 0; 0, -r]) (hb : ρ b = Matrix.toLin' !![0, 1; -1, 0]) :
    conductor ρ ((OneResidue.onTorus a b).residue ()) = 2 := by
  rw [OneResidue.residue_onTorus, conductor_word, ha, hb]
  have e : Matrix.toLin' !![r, 0; 0, -r] * Matrix.toLin' !![0, 1; -1, 0] - Matrix.toLin' !![0, 1; -1, 0] * Matrix.toLin' !![r, 0; 0, -r]
      = Matrix.toLin' (!![0, 2 * r; 2 * r, 0] : Matrix (Fin 2) (Fin 2) k) := by
    ext i j; fin_cases i <;> fin_cases j <;> simp [Matrix.mulVec, dotProduct, Fin.sum_univ_two, Pi.single_apply] <;> ring
  have hr0 : 2 * r ≠ 0 := mul_ne_zero h2 (by rintro rfl; simp at hr)
  have ht : range (Matrix.toLin' (!![0, 2 * r; 2 * r, 0] : Matrix (Fin 2) (Fin 2) k)) = ⊤ := by
    rw [range_eq_top]; intro w
    refine ⟨![(2 * r)⁻¹ * w 1, (2 * r)⁻¹ * w 0], ?_⟩
    ext i; fin_cases i <;> simp [Matrix.mulVec, dotProduct, Fin.sum_univ_two, -mul_inv_rev, mul_inv_cancel_left₀ hr0]
  rw [e, ht, finrank_top, finrank_fin_fun]

end Conductor
