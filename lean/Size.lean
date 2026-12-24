import Conductor
import Mathlib.Analysis.Complex.Polynomial.Basic
import Mathlib.Analysis.InnerProductSpace.Adjoint
import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.Analysis.InnerProductSpace.ProdL2
import Mathlib.Analysis.InnerProductSpace.Projection.FiniteDimensional
import Mathlib.Analysis.Matrix.Hermitian
import Mathlib.LinearAlgebra.Eigenspace.Minpoly
import Mathlib.Tactic

/-!
# The size of the gap when `A` satisfies the relations of the group

`A₀, A₁, A₂` are symmetric maps of a space `V` of finite dimension `d` (a compact group, the factor `i` taken out).  The commutator does not change its rank when
`A` is scaled, and the least value of `D·D = Σ (kᵢ + Aᵢ)²` scales to 0.  The rule `[A₀, A₁] = i A₂`, in cyclic order, is linear in `A` on one side and
quadratic on the other, and it fixes the scale: the least value is `(d - 1)/2` when `A` keeps no subspace.
-/

open Module LinearMap Complex

namespace Size

variable {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℂ V]

local notation "⟪" x ", " y "⟫" => inner ℂ x y

/-- The relations of SU(2). -/
def Rule (A : Fin 3 → End ℂ V) : Prop :=
  A 0 * A 1 - A 1 * A 0 = I • A 2 ∧ A 1 * A 2 - A 2 * A 1 = I • A 0 ∧ A 2 * A 0 - A 0 * A 2 = I • A 1

/-- `A` keeps no subspace besides 0 and the whole. -/
def NoCommon (A : Fin 3 → End ℂ V) : Prop := ∀ W : Submodule ℂ V, (∀ i, ∀ v ∈ W, A i v ∈ W) → W = ⊥ ∨ W = ⊤

/-- `D·D` on the wave `k` with the vector `v`: `Σ |(kᵢ + Aᵢ) v|²`. -/
noncomputable def DD (A : Fin 3 → End ℂ V) (k : Fin 3 → ℝ) (v : V) : ℝ := ∑ i, ‖(k i : ℂ) • v + A i v‖ ^ 2

/-! ### Scaling -/

/-- The rank of the commutator does not notice the scale. -/
theorem rank_scale {t : ℂ} (ht : t ≠ 0) (B C : End ℂ V) :
    finrank ℂ (range ((t • B) * (t • C) - (t • C) * (t • B))) = finrank ℂ (range (B * C - C * B)) := by
  have : (t • B) * (t • C) - (t • C) * (t • B) = (t * t) • (B * C - C * B) := by
    rw [smul_mul_smul_comm, smul_mul_smul_comm, smul_sub]
  rw [this, range_smul _ _ (mul_ne_zero ht ht)]

/-- The value of `D·D` scales with the square. -/
theorem DD_scale (A : Fin 3 → End ℂ V) (k : Fin 3 → ℝ) (t : ℝ) (v : V) :
    DD (fun i => (t : ℂ) • A i) (fun i => t * k i) v = t ^ 2 * DD A k v := by
  rw [DD, DD, Finset.mul_sum]
  refine Finset.sum_congr rfl fun i _ => ?_
  have : ((t * k i : ℝ) : ℂ) • v + ((t : ℂ) • A i) v = (t : ℂ) • ((k i : ℂ) • v + A i v) := by
    rw [LinearMap.smul_apply]; push_cast; module
  rw [this, norm_smul, mul_pow, Complex.norm_real, Real.norm_eq_abs, sq_abs]

/-- **The rule fixes the scale**: if `A ≠ 0` satisfies it, `t A` satisfies it only for `t = 0` and `t = 1`. -/
theorem rule_scale {A : Fin 3 → End ℂ V} (hA : Rule A) (h0 : ∃ i, A i ≠ 0) (t : ℂ) :
    Rule (fun i => t • A i) ↔ t = 0 ∨ t = 1 := by
  have key : ∀ B C E : End ℂ V, B * C - C * B = I • E → (t • B) * (t • C) - (t • C) * (t • B) = I • t • E → E ≠ 0 → t = 0 ∨ t = 1 := by
    intro B C E h1 h2 hE
    rw [smul_mul_smul_comm, smul_mul_smul_comm, ← smul_sub, h1, ← sub_eq_zero] at h2
    have h3 : (I * (t * (t - 1))) • E = 0 := by rw [← h2]; module
    rcases smul_eq_zero.1 h3 with h | h
    · rcases mul_eq_zero.1 ((mul_eq_zero.1 h).resolve_left I_ne_zero) with h | h
      · exact Or.inl h
      · exact Or.inr (sub_eq_zero.1 h)
    · exact absurd h hE
  constructor
  · rintro ⟨h1, h2, h3⟩
    obtain ⟨i, hi⟩ := h0
    fin_cases i
    · exact key _ _ _ hA.2.1 h2 hi
    · exact key _ _ _ hA.2.2 h3 hi
    · exact key _ _ _ hA.1 h1 hi
  · rintro (rfl | rfl)
    · simp [Rule]
    · simpa using hA

/-! ### The string of a highest vector -/

/-- `E = A₀ + i A₁` raises the number of `A₂` by 1. -/
def up (A : Fin 3 → End ℂ V) : End ℂ V := A 0 + I • A 1
/-- `F = A₀ - i A₁` lowers it by 1. -/
def down (A : Fin 3 → End ℂ V) : End ℂ V := A 0 - I • A 1

variable {A : Fin 3 → End ℂ V}

theorem rel01 (hA : Rule A) (v : V) : A 0 (A 1 v) = A 1 (A 0 v) + I • A 2 v := by
  have h := LinearMap.congr_fun hA.1 v
  simp only [LinearMap.sub_apply, mul_apply_eq_comp, LinearMap.smul_apply] at h
  rw [← h]; abel

theorem rel12 (hA : Rule A) (v : V) : A 1 (A 2 v) = A 2 (A 1 v) + I • A 0 v := by
  have h := LinearMap.congr_fun hA.2.1 v
  simp only [LinearMap.sub_apply, mul_apply_eq_comp, LinearMap.smul_apply] at h
  rw [← h]; abel

theorem rel20 (hA : Rule A) (v : V) : A 2 (A 0 v) = A 0 (A 2 v) + I • A 1 v := by
  have h := LinearMap.congr_fun hA.2.2 v
  simp only [LinearMap.sub_apply, mul_apply_eq_comp, LinearMap.smul_apply] at h
  rw [← h]; abel

theorem up_apply (v : V) : up A v = A 0 v + I • A 1 v := rfl
theorem down_apply (v : V) : down A v = A 0 v - I • A 1 v := rfl

theorem rel_up (hA : Rule A) (v : V) : A 2 (up A v) = up A (A 2 v) + up A v := by
  simp only [up_apply, map_add, map_smul, rel20 hA, rel12 hA, smul_add, smul_smul, I_mul_I, neg_smul, one_smul]; abel

theorem rel_down (hA : Rule A) (v : V) : A 2 (down A v) = down A (A 2 v) - down A v := by
  simp only [down_apply, map_sub, map_smul, rel20 hA, rel12 hA, smul_add, smul_smul, I_mul_I, neg_smul, one_smul]; abel

theorem rel_up_down (hA : Rule A) (v : V) : up A (down A v) = down A (up A v) + (2 : ℂ) • A 2 v := by
  simp only [up_apply, down_apply, map_add, map_sub, map_smul, rel01 hA, smul_add, smul_sub, smul_smul, I_mul_I, neg_smul, one_smul, two_smul]
  abel

/-- `Σ Aᵢ²`. -/
def square (A : Fin 3 → End ℂ V) : End ℂ V := ∑ i, A i * A i

theorem square_apply (v : V) : square A v = A 0 (A 0 v) + A 1 (A 1 v) + A 2 (A 2 v) := by
  simp [square, Fin.sum_univ_three]

theorem square_eq (hA : Rule A) (v : V) : square A v = down A (up A v) + A 2 (A 2 v) + A 2 v := by
  simp only [square_apply, up_apply, down_apply, map_add, map_smul, rel01 hA, smul_add, smul_sub, smul_smul, I_mul_I, neg_smul, one_smul]
  abel

theorem square_comm (hA : Rule A) (i : Fin 3) (v : V) : square A (A i v) = A i (square A v) := by
  have h01 := rel01 hA; have h12 := rel12 hA; have h20 := rel20 hA
  fin_cases i <;> simp only [square_apply, map_add, Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk]
  · rw [h20 v, map_add, h20, map_smul, h01 (A 1 v), h01 v, map_add, map_smul, h12 v, smul_add]; abel
  · rw [h01 v, map_add, h01, map_smul, h12 (A 2 v), h12 v, map_add, map_smul, h20 v, smul_add]; abel
  · rw [h12 v, map_add, h12, map_smul, h20 (A 0 v), h20 v, map_add, map_smul, h01 v, smul_add]; abel

variable {v : V} {μ : ℂ}

theorem string_two (hA : Rule A) (hv : A 2 v = μ • v) (i : ℕ) : A 2 ((down A ^ i) v) = (μ - i) • (down A ^ i) v := by
  induction i with
  | zero => simpa using hv
  | succ i ih =>
    rw [pow_succ', mul_apply_eq_comp, rel_down hA, ih, map_smul]; push_cast; module

theorem string_up (hA : Rule A) (hv : A 2 v = μ • v) (h0 : up A v = 0) (i : ℕ) :
    up A ((down A ^ (i + 1)) v) = ((i + 1) * (2 * μ - i)) • (down A ^ i) v := by
  induction i with
  | zero => rw [pow_one, rel_up_down hA, h0, map_zero, hv]; simp; module
  | succ i ih =>
    rw [pow_succ', mul_apply_eq_comp, rel_up_down hA, ih, string_two hA hv, map_smul, ← mul_apply_eq_comp, ← pow_succ']
    push_cast; module

variable [FiniteDimensional ℂ V]

/-- The string stops after a whole number `n` of steps, and `n = 2μ`. -/
theorem string_stops (hA : Rule A) (hv : A 2 v = μ • v) (h0 : up A v = 0) (hv0 : v ≠ 0) :
    ∃ n : ℕ, 2 * μ = n ∧ (down A ^ (n + 1)) v = 0 ∧ ∀ i ≤ n, (down A ^ i) v ≠ 0 := by
  classical
  have hex : ∃ i, (down A ^ i) v = 0 := by
    by_contra! h
    have hli : LinearIndependent ℂ fun i : ℕ => (down A ^ i) v :=
      End.eigenvectors_linearIndependent' (A 2) (fun i : ℕ => μ - i) (fun i j h => by simpa using h) _ fun i =>
        ⟨End.mem_eigenspace_iff.2 (string_two hA hv i), h i⟩
    exact Module.Finite.not_linearIndependent_of_infinite _ hli
  obtain ⟨n, hn⟩ : ∃ n, Nat.find hex = n + 1 := Nat.exists_eq_succ_of_ne_zero fun h => hv0 (by
    have := Nat.find_spec hex; rw [h] at this; simpa using this)
  have hlt : ∀ i ≤ n, (down A ^ i) v ≠ 0 := fun i hi => Nat.find_min hex (by omega)
  have hz : (down A ^ (n + 1)) v = 0 := hn ▸ Nat.find_spec hex
  refine ⟨n, ?_, hz, hlt⟩
  have h := string_up hA hv h0 n
  rw [hz, map_zero, eq_comm, smul_eq_zero, mul_eq_zero, sub_eq_zero] at h
  rcases h with (h | h) | h
  · exact absurd h (Nat.cast_add_one_ne_zero n)
  · exact h
  · exact absurd h (hlt n le_rfl)

/-- A highest vector exists. -/
theorem exists_highest [Nontrivial V] (hA : Rule A) : ∃ (μ : ℂ) (v : V), v ≠ 0 ∧ A 2 v = μ • v ∧ up A v = 0 := by
  have hfin : { μ : ℂ | (A 2).HasEigenvalue μ }.Finite := End.finite_hasEigenvalue (A 2)
  obtain ⟨c, hc⟩ := End.exists_eigenvalue (A 2)
  obtain ⟨μ, hμ, hmax⟩ := Set.exists_max_image _ Complex.re hfin ⟨c, hc⟩
  obtain ⟨v, hv⟩ := End.HasEigenvalue.exists_hasEigenvector hμ
  refine ⟨μ, v, hv.2, hv.apply_eq_smul, ?_⟩
  by_contra h
  have h1 : A 2 (up A v) = (μ + 1) • up A v := by rw [rel_up hA, hv.apply_eq_smul, map_smul]; module
  have h2 := hmax (μ + 1) (End.hasEigenvalue_of_hasEigenvector ⟨End.mem_eigenspace_iff.2 h1, h⟩)
  simp at h2
  linarith

omit [FiniteDimensional ℂ V] in
theorem string_independent (hA : Rule A) (hv : A 2 v = μ • v) {n : ℕ} (hne : ∀ i ≤ n, (down A ^ i) v ≠ 0) :
    LinearIndependent ℂ fun i : Fin (n + 1) => (down A ^ (i : ℕ)) v :=
  End.eigenvectors_linearIndependent' (A 2) (fun i : Fin (n + 1) => μ - (i : ℕ)) (fun i j h => by simpa [Fin.ext_iff] using h) _ fun i =>
    ⟨End.mem_eigenspace_iff.2 (string_two hA hv i), hne i (by omega)⟩

omit [FiniteDimensional ℂ V] in
theorem zero_eq (v : V) : A 0 v = (1 / 2 : ℂ) • (up A v + down A v) := by rw [up_apply, down_apply]; module
omit [FiniteDimensional ℂ V] in
theorem one_eq (v : V) : A 1 v = (-I / 2 : ℂ) • (up A v - down A v) := by
  have : (-I / 2 : ℂ) • (up A v - down A v) = (-(I * I)) • A 1 v := by rw [up_apply, down_apply]; module
  rw [this, I_mul_I, neg_neg, one_smul]

omit [FiniteDimensional ℂ V] in
/-- The string spans, when `A` keeps no subspace. -/
theorem string_spans (hA : Rule A) (hn : NoCommon A) (hv : A 2 v = μ • v) (h0 : up A v = 0) (hv0 : v ≠ 0) {n : ℕ}
    (hz : (down A ^ (n + 1)) v = 0) : Submodule.span ℂ (Set.range fun i : Fin (n + 1) => (down A ^ (i : ℕ)) v) = ⊤ := by
  set W := Submodule.span ℂ (Set.range fun i : Fin (n + 1) => (down A ^ (i : ℕ)) v) with hW
  have hmem : ∀ i, i ≤ n → (down A ^ i) v ∈ W := fun i hi => Submodule.subset_span ⟨⟨i, by omega⟩, rfl⟩
  have hkeep : ∀ B : End ℂ V, (∀ i ≤ n, B ((down A ^ i) v) ∈ W) → ∀ w ∈ W, B w ∈ W := fun B hB => by
    change W ≤ W.comap B
    rw [hW, Submodule.span_le, ← hW]
    rintro _ ⟨i, rfl⟩; exact hB i (by omega)
  have h2 := hkeep (A 2) fun i hi => by rw [string_two hA hv]; exact Submodule.smul_mem _ _ (hmem i hi)
  have hu := hkeep (up A) fun i hi => by
    rcases i with _ | i
    · simp [h0]
    · rw [string_up hA hv h0]; exact Submodule.smul_mem _ _ (hmem i (by omega))
  have hd := hkeep (down A) fun i hi => by
    rw [← mul_apply_eq_comp, ← pow_succ']
    rcases Nat.lt_or_ge i n with h | h
    · exact hmem _ h
    · rw [le_antisymm hi h, hz]; exact Submodule.zero_mem _
  rcases hn W (fun i => by
    fin_cases i
    · intro w hw; change A 0 w ∈ W; rw [zero_eq]; exact Submodule.smul_mem _ _ (Submodule.add_mem _ (hu w hw) (hd w hw))
    · intro w hw; change A 1 w ∈ W; rw [one_eq]; exact Submodule.smul_mem _ _ (Submodule.sub_mem _ (hu w hw) (hd w hw))
    · exact h2) with h | h
  · exact absurd ((Submodule.mem_bot ℂ).1 (h ▸ hmem 0 (Nat.zero_le _))) (by simpa using hv0)
  · exact h

/-- **The whole number.**  When `A` satisfies the rule and keeps no subspace, there is a highest vector whose number is `(d - 1)/2`, and
`Σ Aᵢ²` is the number `μ(μ + 1)` on all of `V`. -/
theorem highest [Nontrivial V] (hA : Rule A) (hn : NoCommon A) : ∃ (n : ℕ) (v : V), finrank ℂ V = n + 1 ∧ v ≠ 0 ∧
    A 2 v = ((n : ℂ) / 2) • v ∧ up A v = 0 ∧ (down A ^ (n + 1)) v = 0 ∧ (∀ i ≤ n, (down A ^ i) v ≠ 0) ∧
    ∀ w, square A w = ((n : ℂ) / 2 * ((n : ℂ) / 2 + 1)) • w := by
  obtain ⟨μ, v, hv0, hv, h0⟩ := exists_highest hA
  obtain ⟨n, h2, hz, hne⟩ := string_stops hA hv h0 hv0
  have hμ : μ = (n : ℂ) / 2 := by rw [← h2]; ring
  subst hμ
  refine ⟨n, v, ?_, hv0, hv, h0, hz, hne, ?_⟩
  · rw [← finrank_top ℂ V, ← string_spans hA hn hv h0 hv0 hz, finrank_span_eq_card (string_independent hA hv hne), Fintype.card_fin]
  · rcases hn (End.eigenspace (square A) ((n : ℂ) / 2 * ((n : ℂ) / 2 + 1)))
      (fun i w hw => by rw [End.mem_eigenspace_iff] at hw ⊢; rw [square_comm hA, hw, map_smul]) with h | h
    · refine absurd ((Submodule.mem_bot ℂ).1 (h ▸ End.mem_eigenspace_iff.2 ?_)) hv0
      rw [square_eq hA, h0, map_zero, hv, map_smul, hv]; module
    · intro w; exact End.mem_eigenspace_iff.1 (h ▸ Submodule.mem_top)

/-! ### The least value of `D·D` -/

theorem self_re {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E] (x : E) : (inner ℂ x x).re = ‖x‖ ^ 2 :=
  inner_self_eq_norm_sq (𝕜 := ℂ) x

theorem smul_self_re {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E] (c : ℝ) (x : E) :
    (inner ℂ x ((c : ℂ) • x)).re = c * ‖x‖ ^ 2 := by rw [inner_smul_right, Complex.re_ofReal_mul, self_re]

omit [FiniteDimensional ℂ V] in
/-- If `S` is symmetric and `S² + S = μ(μ + 1)` on `ψ`, then `S ≤ μ` on `ψ`. -/
theorem le_of_square {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E] {S : E →ₗ[ℂ] E} (hS : S.IsSymmetric) {ψ : E} {μ : ℝ}
    (hμ : 0 ≤ μ) (h : S (S ψ) + S ψ = ((μ * (μ + 1) : ℝ) : ℂ) • ψ) : (inner ℂ ψ (S ψ)).re ≤ μ * ‖ψ‖ ^ 2 := by
  have h1 : ‖(μ : ℂ) • ψ - S ψ‖ ^ 2 = μ ^ 2 * ‖ψ‖ ^ 2 - 2 * (μ * (inner ℂ ψ (S ψ)).re) + ‖S ψ‖ ^ 2 := by
    rw [@norm_sub_sq ℂ, norm_smul, mul_pow, inner_smul_left]
    simp
  have h2 : ‖S ψ‖ ^ 2 = μ * (μ + 1) * ‖ψ‖ ^ 2 - (inner ℂ ψ (S ψ)).re := by
    have e : S (S ψ) = ((μ * (μ + 1) : ℝ) : ℂ) • ψ - S ψ := by rw [← h]; abel
    rw [← self_re, hS ψ (S ψ), e, inner_sub_right, Complex.sub_re, smul_self_re]
  have h3 := sq_nonneg ‖(μ : ℂ) • ψ - S ψ‖
  rw [h1, h2] at h3
  nlinarith

/-- `σ·A` on pairs of vectors: the constant part of the geometric `D`. -/
def spin (A : Fin 3 → End ℂ V) : WithLp 2 (V × V) →ₗ[ℂ] WithLp 2 (V × V) where
  toFun p := WithLp.toLp 2 (A 2 p.fst + down A p.snd, up A p.fst - A 2 p.snd)
  map_add' p q := by
    apply (WithLp.equiv 2 (V × V)).injective
    ext <;> simp <;> abel
  map_smul' c p := by
    apply (WithLp.equiv 2 (V × V)).injective
    ext <;> simp [smul_add, smul_sub]

variable (hs : ∀ i, (A i).IsSymmetric)
include hs

omit [FiniteDimensional ℂ V] in
theorem down_adjoint (x y : V) : ⟪down A x, y⟫ = ⟪x, up A y⟫ := by
  rw [down_apply, up_apply, inner_sub_left, inner_add_right, inner_smul_left, inner_smul_right, hs 0, hs 1, conj_I]; ring

omit [FiniteDimensional ℂ V] in
theorem up_adjoint (x y : V) : ⟪up A x, y⟫ = ⟪x, down A y⟫ := by
  rw [down_apply, up_apply, inner_add_left, inner_sub_right, inner_smul_left, inner_smul_right, hs 0, hs 1, conj_I]; ring

omit [FiniteDimensional ℂ V] in
theorem spin_symmetric : (spin A).IsSymmetric := by
  intro p q
  simp only [spin, LinearMap.coe_mk, AddHom.coe_mk, WithLp.prod_inner_apply, inner_add_left, inner_add_right, inner_sub_left, inner_sub_right,
    down_adjoint hs, up_adjoint hs]
  have h1 := hs 2 p.fst q.fst
  have h2 := hs 2 p.snd q.snd
  simp only [WithLp.ofLp_fst, WithLp.ofLp_snd] at *
  rw [h1, h2]; ring

omit [FiniteDimensional ℂ V] hs in
theorem spin_square (hA : Rule A) (p : WithLp 2 (V × V)) :
    spin A (spin A p) + spin A p = WithLp.toLp 2 (square A p.fst, square A p.snd) := by
  apply (WithLp.equiv 2 (V × V)).injective
  ext
  · simp [spin, square_eq hA, rel_down hA, map_add, map_sub]; abel
  · simp [spin, square_eq hA, rel_up hA, rel_up_down hA, map_add, map_sub, two_smul]; abel

omit [FiniteDimensional ℂ V] in
/-- The value of `Aᵢ` on `v` is a real number. -/
theorem value_real (i : Fin 3) (v : V) : ⟪v, A i v⟫ = ((⟪v, A i v⟫).re : ℂ) := by
  apply Complex.ext
  · simp
  · rw [Complex.ofReal_im]
    have : (starRingEnd ℂ) ⟪v, A i v⟫ = ⟪v, A i v⟫ := by rw [inner_conj_symm]; exact hs i v v
    exact Complex.conj_eq_iff_im.1 this

omit [FiniteDimensional ℂ V] in
/-- **In every direction `u` the value of `u·A` is at most `μ |u|`**, when `Σ Aᵢ² = μ(μ + 1)`. -/
theorem value_le (hA : Rule A) {μ : ℝ} (hμ : 0 ≤ μ) {v : V} (hv : square A v = ((μ * (μ + 1) : ℝ) : ℂ) • v) (u : Fin 3 → ℝ) :
    ∑ i, u i * (⟪v, A i v⟫).re ≤ μ * √(∑ i, u i ^ 2) * ‖v‖ ^ 2 := by
  obtain ⟨a, ha⟩ : ∃ a : Fin 3 → ℝ, ∀ i, ⟪v, A i v⟫ = (a i : ℂ) := ⟨_, fun i => value_real hs i v⟩
  simp only [ha, Complex.ofReal_re]
  have hval : ∀ α : ℝ, ∀ β : ℂ, (α ^ 2 - ‖β‖ ^ 2) * a 2 + 2 * α * (β.re * a 0 + β.im * a 1) ≤
      μ * ((α ^ 2 + ‖β‖ ^ 2) * ‖v‖ ^ 2) := by
    intro α β
    have h := le_of_square (spin_symmetric hs) (ψ := WithLp.toLp 2 ((α : ℂ) • v, β • v)) hμ (by
      rw [spin_square hA]
      apply (WithLp.equiv 2 (V × V)).injective
      ext
      · simp [hv, -Complex.coe_smul]; module
      · simp [hv, -Complex.coe_smul]; module)
    rw [WithLp.prod_norm_sq_eq_of_L2] at h
    simp only [spin, LinearMap.coe_mk, AddHom.coe_mk, WithLp.prod_inner_apply, WithLp.toLp_fst, WithLp.toLp_snd, map_smul, inner_add_right,
      inner_sub_right, inner_smul_left,
      inner_smul_right, up_apply, down_apply, norm_smul, ha] at h
    rw [Complex.sq_norm, Complex.normSq_apply]
    rw [mul_pow, mul_pow, Complex.sq_norm β, Complex.normSq_apply, Complex.norm_real, Real.norm_eq_abs, sq_abs] at h
    simp at h
    nlinarith [h]
  set r := √(∑ i, u i ^ 2) with hr
  have hr0 : 0 ≤ r := Real.sqrt_nonneg _
  have hr2 : r ^ 2 = u 0 ^ 2 + u 1 ^ 2 + u 2 ^ 2 := by
    rw [hr, Real.sq_sqrt (Finset.sum_nonneg fun i _ => sq_nonneg _), Fin.sum_univ_three]
  rw [Fin.sum_univ_three]
  have hge : 0 ≤ r + u 2 := by nlinarith [sq_nonneg (u 0), sq_nonneg (u 1), abs_le_of_sq_le_sq' (a := u 2) (b := r) (by nlinarith [sq_nonneg (u 0), sq_nonneg (u 1)]) hr0]
  rcases hge.eq_or_lt with h0 | hpos
  · have hu2 : u 2 = -r := by linarith
    have h01 : u 0 ^ 2 + u 1 ^ 2 = 0 := by rw [hu2] at hr2; nlinarith
    have hu0 : u 0 = 0 := by nlinarith [sq_nonneg (u 0), sq_nonneg (u 1)]
    have hu1 : u 1 = 0 := by nlinarith [sq_nonneg (u 0), sq_nonneg (u 1)]
    have h := hval 0 1
    simp at h
    rw [hu0, hu1, hu2]; nlinarith
  · have h := hval (r + u 2) ⟨u 0, u 1⟩
    rw [Complex.sq_norm, Complex.normSq_apply] at h
    simp only at h
    have e : u 0 * u 0 + u 1 * u 1 = (r - u 2) * (r + u 2) := by nlinarith
    rw [e] at h
    have h' : (2 * (r + u 2)) * (u 0 * a 0 + u 1 * a 1 + u 2 * a 2) ≤
        (2 * (r + u 2)) * (μ * r * ‖v‖ ^ 2) := by nlinarith
    exact le_of_mul_le_mul_left h' (by linarith)

omit [FiniteDimensional ℂ V] in
theorem DD_eq {c : ℝ} {v : V} (hv : square A v = (c : ℂ) • v) (k : Fin 3 → ℝ) :
    DD A k v = (∑ i, k i ^ 2 + c) * ‖v‖ ^ 2 + 2 * ∑ i, k i * (⟪v, A i v⟫).re := by
  have h1 : ∑ i, ‖A i v‖ ^ 2 = c * ‖v‖ ^ 2 := by
    have h := congrArg (fun w => (⟪v, w⟫).re) hv
    simp only [square, LinearMap.sum_apply, mul_apply_eq_comp, inner_sum] at h
    rw [Complex.re_sum, smul_self_re] at h
    have h2 : ∀ i, (⟪v, A i (A i v)⟫).re = ‖A i v‖ ^ 2 := fun i => by
      rw [← hs i v (A i v), self_re]
    simp_rw [h2] at h
    exact h
  have h3 : ∀ i, ‖(k i : ℂ) • v + A i v‖ ^ 2 = k i ^ 2 * ‖v‖ ^ 2 + 2 * (k i * (⟪v, A i v⟫).re) + ‖A i v‖ ^ 2 := fun i => by
    rw [@norm_add_sq ℂ, norm_smul, mul_pow, inner_smul_left]; simp
  rw [DD]; simp_rw [h3]
  rw [Finset.sum_add_distrib, Finset.sum_add_distrib, h1, ← Finset.sum_mul, ← Finset.mul_sum]; ring

omit [FiniteDimensional ℂ V] in
/-- The value of `D·D` on the wave `k` is at least `(|k| - μ)² + μ`. -/
theorem DD_ge (hA : Rule A) {μ : ℝ} (hμ : 0 ≤ μ) {v : V} (hv : square A v = ((μ * (μ + 1) : ℝ) : ℂ) • v) (k : Fin 3 → ℝ) :
    μ * ‖v‖ ^ 2 ≤ DD A k v := by
  have h := value_le hs hA hμ hv fun i => -k i
  simp only [neg_mul, Finset.sum_neg_distrib, neg_sq] at h
  rw [DD_eq hs hv]
  have hr2 : √(∑ i, k i ^ 2) ^ 2 = ∑ i, k i ^ 2 := Real.sq_sqrt (Finset.sum_nonneg fun i _ => sq_nonneg _)
  have h1 : 0 ≤ (√(∑ i, k i ^ 2) - μ) ^ 2 * ‖v‖ ^ 2 := by positivity
  rw [← hr2]; nlinarith

/-- **The size of the gap.**  When `A` satisfies the rule and keeps no subspace, the least value of `D·D` over all real waves and all vectors
of length 1 is `(d - 1)/2`. -/
theorem size [Nontrivial V] (hA : Rule A) (hn : NoCommon A) :
    IsLeast { x | ∃ (k : Fin 3 → ℝ) (v : V), ‖v‖ = 1 ∧ DD A k v = x } (((finrank ℂ V : ℝ) - 1) / 2) := by
  obtain ⟨n, v, hd, hv0, hv, h0, -, -, hsq⟩ := highest hA hn
  have hμ : ((finrank ℂ V : ℝ) - 1) / 2 = (n : ℝ) / 2 := by rw [hd]; push_cast; ring
  have hsq' : ∀ w, square A w = (((n : ℝ) / 2 * ((n : ℝ) / 2 + 1) : ℝ) : ℂ) • w := fun w => by rw [hsq]; push_cast; rfl
  rw [hμ]
  constructor
  · obtain ⟨w, hw, hw2⟩ : ∃ w : V, ‖w‖ = 1 ∧ A 2 w = ((n : ℂ) / 2) • w :=
      ⟨((‖v‖⁻¹ : ℝ) : ℂ) • v, by rw [norm_smul, Complex.norm_real, norm_inv, norm_norm, inv_mul_cancel₀ (norm_ne_zero_iff.2 hv0)],
        by rw [map_smul, hv, smul_comm]⟩
    refine ⟨![0, 0, -(n / 2 : ℝ)], w, hw, ?_⟩
    have h2 : (⟪w, A 2 w⟫).re = (n : ℝ) / 2 := by
      rw [hw2, inner_smul_right, inner_self_eq_norm_sq_to_K, hw]; simp
    rw [DD_eq hs (hsq' w), Fin.sum_univ_three, Fin.sum_univ_three, hw]
    simp only [Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two, Matrix.head_cons, Matrix.tail_cons, h2]
    ring
  · rintro x ⟨k, w, hw, rfl⟩
    have := DD_ge hs hA (by positivity) (hsq' w) k
    rwa [hw, one_pow, mul_one] at this

/-- **Count and size together.**  For `A` that satisfies the rule and keeps no subspace: either `d = 1` and `A = 0`, or the commutator has rank at
least 2 and `D·D` is at least 1/2 on every real wave. -/
theorem count_and_size [Nontrivial V] (hA : Rule A) (hn : NoCommon A) :
    (finrank ℂ V = 1 ∧ ∀ i, A i = 0) ∨
      (2 ≤ finrank ℂ (range (A 0 * A 1 - A 1 * A 0)) ∧ ∀ k v, 1 / 2 * ‖v‖ ^ 2 ≤ DD A k v) := by
  have hn' : Conductor.NoCommon (A 0) (A 1) := fun W h0 h1 => hn W fun i => by
    fin_cases i
    · exact h0
    · exact h1
    · intro v hv
      have e : A 2 v = (-I) • (A 0 (A 1 v) - A 1 (A 0 v)) := by
        rw [rel01 hA, add_sub_cancel_left, smul_smul, neg_mul, I_mul_I, neg_neg, one_smul]
      change A 2 v ∈ W
      rw [e]
      exact Submodule.smul_mem _ _ (Submodule.sub_mem _ (h0 _ (h1 _ hv)) (h1 _ (h0 _ hv)))
  by_cases hc : A 0 * A 1 - A 1 * A 0 = 0
  · left
    have h2 : A 2 = 0 := by
      have := hA.1; rw [hc, eq_comm, smul_eq_zero] at this; exact this.resolve_left I_ne_zero
    refine ⟨Conductor.one_of_commute hn' hc, fun i => ?_⟩
    have h0 : A 0 = 0 := by
      have := hA.2.1; rw [h2, mul_zero, zero_mul, sub_zero, eq_comm, smul_eq_zero] at this; exact this.resolve_left I_ne_zero
    have h1 : A 1 = 0 := by
      have := hA.2.2; rw [h2, mul_zero, zero_mul, sub_zero, eq_comm, smul_eq_zero] at this; exact this.resolve_left I_ne_zero
    fin_cases i
    · exact h0
    · exact h1
    · exact h2
  · right
    have h1 := Conductor.rank_ne_one hn'
    have h2 : finrank ℂ (range (A 0 * A 1 - A 1 * A 0)) ≠ 0 := by
      rw [Ne, Submodule.finrank_eq_zero, range_eq_bot]; exact hc
    refine ⟨by omega, fun k v => ?_⟩
    obtain ⟨n, -, hd, -, -, -, -, -, hsq⟩ := highest hA hn
    have hn1 : 1 ≤ n := by
      rcases Nat.eq_zero_or_pos n with h | h
      · exact absurd (Conductor.commute_of_one (by rw [hd, h]) _ _) hc
      · exact h
    have hsq' : square A v = (((n : ℝ) / 2 * ((n : ℝ) / 2 + 1) : ℝ) : ℂ) • v := by rw [hsq]; push_cast; rfl
    have h3 := DD_ge hs hA (by positivity) hsq' k
    have h4 : (1 : ℝ) ≤ n := by exact_mod_cast hn1
    nlinarith [sq_nonneg ‖v‖]

end Size

namespace Size

open Module LinearMap Complex

local notation "⟪" x ", " y "⟫" => inner ℂ x y

/-! ### Every solution of the rule -/

section Restrict

variable {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℂ V] {A : Fin 3 → End ℂ V}

/-- `A` on a subspace that it keeps. -/
def on (A : Fin 3 → End ℂ V) (W : Submodule ℂ V) (hW : ∀ i, ∀ v ∈ W, A i v ∈ W) : Fin 3 → End ℂ W := fun i => (A i).restrict (hW i)

variable {W : Submodule ℂ V} (hW : ∀ i, ∀ v ∈ W, A i v ∈ W)

theorem rule_on (hA : Rule A) : Rule (on A W hW) :=
  ⟨LinearMap.ext fun w => Subtype.ext (LinearMap.congr_fun hA.1 (w : V)),
    LinearMap.ext fun w => Subtype.ext (LinearMap.congr_fun hA.2.1 (w : V)),
    LinearMap.ext fun w => Subtype.ext (LinearMap.congr_fun hA.2.2 (w : V))⟩

theorem symmetric_on (hs : ∀ i, (A i).IsSymmetric) (i : Fin 3) : (on A W hW i).IsSymmetric := fun x y => hs i x y

theorem DD_on (k : Fin 3 → ℝ) (w : W) : DD (on A W hW) k w = DD A k (w : V) := rfl

end Restrict

universe u

/-- **The gap for every solution of the rule**, in any finite dimension.  When no vector is sent to 0 by all three `Aᵢ`, `D·D` is at least 1/2 on every
real wave. -/
theorem gap_of_rule {V : Type u} [NormedAddCommGroup V] [InnerProductSpace ℂ V] [FiniteDimensional ℂ V] {A : Fin 3 → End ℂ V}
    (hs : ∀ i, (A i).IsSymmetric) (hA : Rule A) (h0 : ∀ v, (∀ i, A i v = 0) → v = 0) (k : Fin 3 → ℝ) (v : V) :
    1 / 2 * ‖v‖ ^ 2 ≤ DD A k v := by
  obtain ⟨N, hN⟩ : ∃ N, finrank ℂ V = N := ⟨_, rfl⟩
  induction N using Nat.strong_induction_on generalizing V with
  | _ N ih =>
  rcases subsingleton_or_nontrivial V with hV | hV
  · rw [Subsingleton.elim v 0, norm_zero]
    have : 0 ≤ DD A k 0 := Finset.sum_nonneg fun i _ => sq_nonneg _
    simpa using this
  by_cases hn : NoCommon A
  · rcases count_and_size hs hA hn with ⟨-, h⟩ | ⟨-, h⟩
    · obtain ⟨x, hx⟩ := exists_ne (0 : V)
      exact absurd (h0 x fun i => by rw [h i]; rfl) hx
    · exact h k v
  · unfold NoCommon at hn
    push Not at hn
    obtain ⟨W, hW, hbot, htop⟩ := hn
    have hW' : ∀ i, ∀ x ∈ Wᗮ, A i x ∈ Wᗮ := fun i x hx => by
      rw [Submodule.mem_orthogonal] at hx ⊢
      intro w hw; rw [← hs i]; exact hx _ (hW i w hw)
    obtain ⟨w, hw, w', hw', rfl⟩ := W.exists_add_mem_mem_orthogonal v
    have pyth : ∀ {x y : V}, x ∈ W → y ∈ Wᗮ → ‖x + y‖ ^ 2 = ‖x‖ ^ 2 + ‖y‖ ^ 2 := fun hx hy => by
      rw [@norm_add_sq ℂ, Submodule.inner_right_of_mem_orthogonal hx hy]; simp
    have hsplit : DD A k (w + w') = DD A k w + DD A k w' := by
      rw [DD, DD, DD, ← Finset.sum_add_distrib]
      refine Finset.sum_congr rfl fun i _ => ?_
      rw [← pyth (W.add_mem (W.smul_mem _ hw) (hW i w hw)) (Wᗮ.add_mem (Wᗮ.smul_mem _ hw') (hW' i w' hw'))]
      congr 2; rw [map_add, smul_add]; abel
    have h1 := ih _ (hN ▸ Submodule.finrank_lt htop) (symmetric_on hW hs) (rule_on hW hA)
      (fun x hx => Subtype.ext (h0 x fun i => congrArg Subtype.val (hx i))) ⟨w, hw⟩ rfl
    have h2 := ih _ (hN ▸ Submodule.finrank_lt fun h => hbot ((Submodule.orthogonal_eq_top_iff W).1 h)) (symmetric_on hW' hs) (rule_on hW' hA)
      (fun x hx => Subtype.ext (h0 x fun i => congrArg Subtype.val (hx i))) ⟨w', hw'⟩ rfl
    rw [DD_on] at h1 h2
    rw [hsplit, pyth hw hw']
    change 1 / 2 * ‖w‖ ^ 2 ≤ _ at h1
    change 1 / 2 * ‖w'‖ ^ 2 ≤ _ at h2
    linarith

/-! ### One solution for each dimension -/

/-- **At most one for each `d`**: two solutions of the same dimension that keep no subspace differ by a change of frame. -/
theorem unique {V V' : Type*} [NormedAddCommGroup V] [InnerProductSpace ℂ V] [FiniteDimensional ℂ V] [Nontrivial V]
    [NormedAddCommGroup V'] [InnerProductSpace ℂ V'] [FiniteDimensional ℂ V'] [Nontrivial V']
    {A : Fin 3 → End ℂ V} {A' : Fin 3 → End ℂ V'} (hA : Rule A) (hn : NoCommon A) (hA' : Rule A') (hn' : NoCommon A')
    (hd : finrank ℂ V = finrank ℂ V') : ∃ φ : V ≃ₗ[ℂ] V', ∀ i v, φ (A i v) = A' i (φ v) := by
  obtain ⟨n, v, h1, hv0, hv, h0, hz, hne, -⟩ := highest hA hn
  obtain ⟨n', v', h1', hv0', hv', h0', hz', hne', -⟩ := highest hA' hn'
  obtain rfl : n = n' := by omega
  let b := Basis.mk (string_independent hA hv hne) (string_spans hA hn hv h0 hv0 hz).ge
  let b' := Basis.mk (string_independent hA' hv' hne') (string_spans hA' hn' hv' h0' hv0' hz').ge
  let φ : V ≃ₗ[ℂ] V' := b.equiv b' (Equiv.refl _)
  have hφ : ∀ i ≤ n + 1, φ ((down A ^ i) v) = (down A' ^ i) v' := by
    intro i hi
    rcases Nat.lt_or_ge i (n + 1) with h | h
    · have := b.equiv_apply (b' := b') ⟨i, h⟩ (Equiv.refl _)
      simpa [b, b'] using this
    · rw [le_antisymm hi h, hz, hz', map_zero]
  have key : ∀ (B : End ℂ V) (B' : End ℂ V'), (∀ i ≤ n, φ (B ((down A ^ i) v)) = B' ((down A' ^ i) v')) → ∀ w, φ (B w) = B' (φ w) := by
    intro B B' h w
    have : φ.toLinearMap ∘ₗ B = B' ∘ₗ φ.toLinearMap := b.ext fun i => by
      have hb : b i = (down A ^ (i : ℕ)) v := by simp [b]
      simp only [LinearMap.comp_apply, LinearEquiv.coe_toLinearMap, hb]
      rw [h i (by omega), hφ i (by omega)]
    exact LinearMap.congr_fun this w
  have k2 := key (A 2) (A' 2) fun i hi => by rw [string_two hA hv, string_two hA' hv', map_smul, hφ i (by omega)]
  have ku := key (up A) (up A') fun i hi => by
    rcases i with _ | i
    · simp [h0, h0']
    · rw [string_up hA hv h0, string_up hA' hv' h0', map_smul, hφ i (by omega)]
  have kd := key (down A) (down A') fun i hi => by
    rw [← mul_apply_eq_comp, ← pow_succ', ← mul_apply_eq_comp, ← pow_succ', hφ (i + 1) (by omega)]
  refine ⟨φ, fun i w => ?_⟩
  fin_cases i
  · change φ (A 0 w) = A' 0 (φ w); rw [zero_eq, zero_eq (A := A'), map_smul, map_add, ku, kd]
  · change φ (A 1 w) = A' 1 (φ w); rw [one_eq, one_eq (A := A'), map_smul, map_sub, ku, kd]
  · exact k2 w

/-! ### The solution of dimension `n + 1` -/

section Exists

open Matrix

variable (n : ℕ)

/-- The raising matrix: `√((i + 1)(n - i))` next to the diagonal. -/
noncomputable def U : Matrix (Fin (n + 1)) (Fin (n + 1)) ℂ :=
  Matrix.of fun i j => if (i : ℕ) + 1 = j then ((√(((i : ℕ) + 1) * (n - (i : ℕ)) : ℝ) : ℝ) : ℂ) else 0

/-- The diagonal matrix with the entries `n/2, n/2 - 1, …, -n/2`. -/
noncomputable def Z : Matrix (Fin (n + 1)) (Fin (n + 1)) ℂ := Matrix.diagonal fun i => ((n / 2 - (i : ℕ) : ℝ) : ℂ)

theorem Z_U : Z n * U n - U n * Z n = U n := by
  ext i j
  rw [Matrix.sub_apply, Z, Matrix.diagonal_mul, Matrix.mul_diagonal, U, Matrix.of_apply]
  split_ifs with h
  · rw [← h]; push_cast; ring
  · simp

theorem U_U (i j : Fin (n + 1)) : (U n * (U n)ᴴ) i j = if i = j then (((i : ℕ) + 1) * (n - (i : ℕ)) : ℂ) else 0 := by
  have hi : (i : ℕ) ≤ n := by omega
  have hsq : ((√(((i : ℕ) + 1) * (n - (i : ℕ)) : ℝ) : ℝ) : ℂ) * ((√(((i : ℕ) + 1) * (n - (i : ℕ)) : ℝ) : ℝ) : ℂ) =
      (((i : ℕ) + 1) * (n - (i : ℕ)) : ℂ) := by
    rw [← Complex.ofReal_mul, Real.mul_self_sqrt (mul_nonneg (by positivity) (sub_nonneg.2 (by exact_mod_cast hi)))]; push_cast; rfl
  rw [Matrix.mul_apply]
  simp only [Matrix.conjTranspose_apply, U, Matrix.of_apply]
  rcases Nat.lt_or_ge i n with h | h
  · rw [Finset.sum_eq_single (⟨i + 1, by omega⟩ : Fin (n + 1))]
    · by_cases hij : i = j
      · subst hij; simp only [ite_true, Complex.star_def, Complex.conj_ofReal]; exact hsq
      · rw [ite_eq_right hij, ite_eq_right (c := (j : ℕ) + 1 = _), star_zero, mul_zero]
        intro h'; apply hij; ext; simp at h'; omega
    · intro b _ hb
      rw [ite_eq_right, zero_mul]; intro h'; apply hb; ext; exact h'.symm
    · simp
  · have hin : (i : ℕ) = n := by omega
    rw [Finset.sum_eq_zero fun b _ => by rw [ite_eq_right (by omega), zero_mul]]
    split_ifs
    · rw [hin]; ring
    · rfl

theorem U_U' (i j : Fin (n + 1)) : ((U n)ᴴ * U n) i j = if i = j then ((i : ℕ) * (n - (i : ℕ) + 1) : ℂ) else 0 := by
  rw [Matrix.mul_apply]
  simp only [Matrix.conjTranspose_apply, U, Matrix.of_apply]
  rcases Nat.eq_zero_or_pos (i : ℕ) with h | h
  · rw [Finset.sum_eq_zero fun b _ => by rw [ite_eq_right (by omega), star_zero, zero_mul]]
    split_ifs
    · rw [h]; simp
    · rfl
  · obtain ⟨m, hm⟩ : ∃ m, (i : ℕ) = m + 1 := ⟨i - 1, by omega⟩
    have hmn : m ≤ n := by omega
    rw [Finset.sum_eq_single (⟨m, by omega⟩ : Fin (n + 1))]
    · by_cases hij : i = j
      · subst hij
        simp only [hm, ite_true, Complex.star_def, Complex.conj_ofReal]
        rw [← Complex.ofReal_mul, Real.mul_self_sqrt (mul_nonneg (by positivity) (sub_nonneg.2 (by exact_mod_cast hmn)))]
        push_cast; ring
      · rw [ite_eq_right hij, ite_eq_right (c := _ = (j : ℕ)), mul_zero]
        intro h'; apply hij; ext; simp at h'; omega
    · intro b _ hb
      rw [ite_eq_right, star_zero, zero_mul]; intro h'; apply hb; ext; simp; omega
    · simp

theorem U_Z : U n * (U n)ᴴ - (U n)ᴴ * U n = (2 : ℂ) • Z n := by
  ext i j
  rw [Matrix.sub_apply, U_U, U_U', Matrix.smul_apply, Z, Matrix.diagonal_apply]
  split_ifs
  · push_cast; simp only [smul_eq_mul]; ring
  · simp

theorem Z_herm : (Z n)ᴴ = Z n := by
  rw [Z, Matrix.diagonal_conjTranspose, show (star fun i : Fin (n + 1) => ((n / 2 - (i : ℕ) : ℝ) : ℂ)) = _ from funext fun i => Complex.conj_ofReal _]

theorem Z_U' : Z n * (U n)ᴴ - (U n)ᴴ * Z n = -(U n)ᴴ := by
  have h := congrArg Matrix.conjTranspose (Z_U n)
  rw [Matrix.conjTranspose_sub, Matrix.conjTranspose_mul, Matrix.conjTranspose_mul, Z_herm] at h
  rw [← neg_sub, h]

/-- The three matrices. -/
noncomputable def M : Fin 3 → Matrix (Fin (n + 1)) (Fin (n + 1)) ℂ :=
  ![(1 / 2 : ℂ) • (U n + (U n)ᴴ), (-I / 2 : ℂ) • (U n - (U n)ᴴ), Z n]

theorem M_herm (i : Fin 3) : (M n i).IsHermitian := by
  unfold Matrix.IsHermitian
  fin_cases i
  · change ((1 / 2 : ℂ) • (U n + (U n)ᴴ))ᴴ = (1 / 2 : ℂ) • (U n + (U n)ᴴ)
    rw [Matrix.conjTranspose_smul, Matrix.conjTranspose_add, Matrix.conjTranspose_conjTranspose, add_comm (U n)ᴴ]; congr 1; simp
  · change ((-I / 2 : ℂ) • (U n - (U n)ᴴ))ᴴ = (-I / 2 : ℂ) • (U n - (U n)ᴴ)
    have : star (-I / 2 : ℂ) = -(-I / 2) := by simp [neg_div]
    rw [Matrix.conjTranspose_smul, Matrix.conjTranspose_sub, Matrix.conjTranspose_conjTranspose, this, neg_smul, ← smul_neg, neg_sub]
  · exact Z_herm n

theorem M_up : M n 0 + I • M n 1 = U n := by
  change (1 / 2 : ℂ) • (U n + (U n)ᴴ) + I • (-I / 2 : ℂ) • (U n - (U n)ᴴ) = U n
  calc _ = (1 / 2 - I * I / 2 : ℂ) • U n + (1 / 2 + I * I / 2 : ℂ) • (U n)ᴴ := by module
    _ = U n := by rw [I_mul_I]; norm_num

theorem M_rule01 : M n 0 * M n 1 - M n 1 * M n 0 = I • M n 2 := by
  change ((1 / 2 : ℂ) • (U n + (U n)ᴴ)) * ((-I / 2 : ℂ) • (U n - (U n)ᴴ)) - ((-I / 2 : ℂ) • (U n - (U n)ᴴ)) * ((1 / 2 : ℂ) • (U n + (U n)ᴴ)) = I • Z n
  have : Z n = (1 / 2 : ℂ) • (U n * (U n)ᴴ - (U n)ᴴ * U n) := by rw [U_Z, smul_smul]; norm_num
  rw [this]
  simp only [Matrix.smul_mul, Matrix.mul_smul, Matrix.mul_sub, Matrix.mul_add, Matrix.add_mul, Matrix.sub_mul]
  module

theorem M_rule12 : M n 1 * M n 2 - M n 2 * M n 1 = I • M n 0 := by
  change ((-I / 2 : ℂ) • (U n - (U n)ᴴ)) * Z n - Z n * ((-I / 2 : ℂ) • (U n - (U n)ᴴ)) = I • (1 / 2 : ℂ) • (U n + (U n)ᴴ)
  calc _ = (I / 2) • ((Z n * U n - U n * Z n) - (Z n * (U n)ᴴ - (U n)ᴴ * Z n)) := by
        simp only [Matrix.smul_mul, Matrix.mul_smul, Matrix.mul_sub, Matrix.sub_mul]; module
    _ = _ := by rw [Z_U, Z_U']; module

theorem M_rule20 : M n 2 * M n 0 - M n 0 * M n 2 = I • M n 1 := by
  change Z n * ((1 / 2 : ℂ) • (U n + (U n)ᴴ)) - ((1 / 2 : ℂ) • (U n + (U n)ᴴ)) * Z n = I • (-I / 2 : ℂ) • (U n - (U n)ᴴ)
  calc _ = (1 / 2 : ℂ) • ((Z n * U n - U n * Z n) + (Z n * (U n)ᴴ - (U n)ᴴ * Z n)) := by
        simp only [Matrix.smul_mul, Matrix.mul_smul, Matrix.mul_add, Matrix.add_mul]; module
    _ = (-(I * I) / 2) • (U n - (U n)ᴴ) := by rw [Z_U, Z_U', I_mul_I]; module
    _ = _ := by rw [smul_smul]; congr 1; ring

/-- The three maps. -/
noncomputable def T (i : Fin 3) : End ℂ (EuclideanSpace ℂ (Fin (n + 1))) := Matrix.toEuclideanLin (M n i)

theorem T_mul (i j : Fin 3) : T n i * T n j = Matrix.toEuclideanLin (M n i * M n j) := (Matrix.toLpLin_mul_same _ _ _).symm

theorem T_rule : Rule (T n) := by
  refine ⟨?_, ?_, ?_⟩
  · rw [T_mul, T_mul, ← map_sub, M_rule01, map_smul]; rfl
  · rw [T_mul, T_mul, ← map_sub, M_rule12, map_smul]; rfl
  · rw [T_mul, T_mul, ← map_sub, M_rule20, map_smul]; rfl

theorem T_up : up (T n) = Matrix.toEuclideanLin (U n) := by
  rw [up, T, T, ← map_smul, ← map_add, M_up]

/-- The raising map sends the vector `w` to 0 only when all its entries but the first are 0. -/
theorem entries {w : EuclideanSpace ℂ (Fin (n + 1))} (h : up (T n) w = 0) (j : Fin (n + 1)) (hj : (j : ℕ) ≠ 0) : w j = 0 := by
  obtain ⟨m, hm⟩ : ∃ m, (j : ℕ) = m + 1 := ⟨j - 1, by omega⟩
  have hmn : m < n := by omega
  rw [T_up] at h
  have h1 : (U n *ᵥ WithLp.ofLp w) ⟨m, by omega⟩ = 0 := congrFun (congrArg WithLp.ofLp h) ⟨m, by omega⟩
  rw [Matrix.mulVec, dotProduct, Finset.sum_eq_single j] at h1
  · simp only [U, Matrix.of_apply, hm, ite_true] at h1
    rcases mul_eq_zero.1 h1 with h' | h'
    · exfalso
      rw [Complex.ofReal_eq_zero, Real.sqrt_eq_zero'] at h'
      have : (0 : ℝ) < ((m : ℝ) + 1) * (n - m) := mul_pos (by positivity) (sub_pos.2 (by exact_mod_cast hmn))
      linarith
    · exact h'
  · intro b _ hb
    simp only [U, Matrix.of_apply]
    rw [ite_eq_right, zero_mul]; intro h'; apply hb; ext; omega
  · simp

/-- **One for each `d`**: the rule has a solution of every dimension `n + 1` that keeps no subspace. -/
theorem exists_solution : ∃ A : Fin 3 → End ℂ (EuclideanSpace ℂ (Fin (n + 1))), (∀ i, (A i).IsSymmetric) ∧ Rule A ∧ NoCommon A := by
  have hr := T_rule n
  refine ⟨T n, fun i => Matrix.isSymmetric_toEuclideanLin_iff.2 (M_herm n i), hr, ?_⟩
  intro W hW
  by_cases hbot : W = ⊥
  · exact Or.inl hbot
  right
  have hWn : Nontrivial W := Submodule.nontrivial_iff_ne_bot.2 hbot
  obtain ⟨μ, w, hw0, hw, hup⟩ := exists_highest (rule_on hW hr)
  have hup' : up (T n) (w : EuclideanSpace ℂ (Fin (n + 1))) = 0 := congrArg Subtype.val hup
  have hw2 : T n 2 (w : EuclideanSpace ℂ (Fin (n + 1))) = μ • (w : EuclideanSpace ℂ (Fin (n + 1))) := congrArg Subtype.val hw
  have hw00 : (w : EuclideanSpace ℂ (Fin (n + 1))) 0 ≠ 0 := by
    intro h0; apply hw0; apply Subtype.ext; ext j
    by_cases hj : (j : ℕ) = 0
    · have : j = 0 := Fin.ext hj
      rw [this]; exact h0
    · exact entries n hup' j hj
  have hμ : 2 * μ = n := by
    have h : (Z n *ᵥ WithLp.ofLp (w : EuclideanSpace ℂ (Fin (n + 1)))) 0 = μ * (w : EuclideanSpace ℂ (Fin (n + 1))) 0 :=
      congrFun (congrArg WithLp.ofLp hw2) 0
    rw [Z, Matrix.mulVec_diagonal] at h
    have := mul_right_cancel₀ hw00 h
    rw [← this]; push_cast; simp; ring
  obtain ⟨m, hm, -, hne⟩ := string_stops (rule_on hW hr) hw hup hw0
  obtain rfl : m = n := by exact_mod_cast hm.symm.trans hμ
  have hcard := (string_independent (rule_on hW hr) hw hne).fintype_card_le_finrank
  apply Submodule.eq_top_of_finrank_eq
  rw [Fintype.card_fin] at hcard
  have := Submodule.finrank_le W
  rw [finrank_euclideanSpace_fin] at this ⊢
  omega

end Exists

end Size
