import Mathlib.Analysis.Complex.Polynomial.Basic
import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.LinearAlgebra.Eigenspace.Triangularizable
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.Tactic

/-!
# A field with no common eigenvector forces a stretch

`D = d + A` with any finite number of directions `ι` and a constant field `A`, whose parts `A i` are symmetric maps of a
finite-dimensional space `V` (the Lie algebra of a compact group, with the factor `i` taken out).  On a wave
`exp(i k·x) v` the product `D·D` is `-Σ (k i + A i)²`.  A wave number `k` is a turn where it is real, and its imaginary
part is a stretch.
-/

open scoped InnerProductSpace ComplexConjugate

namespace Stretch

variable {ι V : Type*} [Fintype ι] [NormedAddCommGroup V] [InnerProductSpace ℂ V]

/-- `Σ (k i + A i)²`, which is `-D·D` on the wave `k`. -/
def DD (A : ι → V →ₗ[ℂ] V) (k : ι → ℂ) (v : V) : V := ∑ i, (k i • (k i • v + A i v) + A i (k i • v + A i v))

/-- A direction of `V` that every part of `A` keeps. -/
def Common (A : ι → V →ₗ[ℂ] V) : Prop := ∃ v : V, v ≠ 0 ∧ ∀ i, ∃ c : ℂ, A i v = c • v

/-- The size of `D` on the wave with the real numbers `p`. -/
noncomputable def size (A : ι → V →ₗ[ℂ] V) (p : ι → ℝ) (v : V) : ℝ := ∑ i, ‖(p i : ℂ) • v + A i v‖ ^ 2

/-- For a complex `k`, the turn part gives the size and the stretch part is subtracted from it. -/
theorem re_inner_DD {A : ι → V →ₗ[ℂ] V} (hA : ∀ i, (A i).IsSymmetric) (k : ι → ℂ) (v : V) :
    (⟪v, DD A k v⟫_ℂ).re = size A (fun i => (k i).re) v - (∑ i, (k i).im ^ 2) * ‖v‖ ^ 2 := by
  have hreal : ∀ i, (⟪v, A i v⟫_ℂ).im = 0 := by
    intro i
    have h1 := hA i v v
    have h2 := inner_conj_symm (𝕜 := ℂ) v (A i v)
    rw [h1] at h2
    exact Complex.conj_eq_iff_im.1 h2
  simp only [DD, size, inner_sum, Complex.re_sum, Finset.sum_mul, ← Finset.sum_sub_distrib]
  refine Finset.sum_congr rfl fun i _ => ?_
  have hn : ‖((k i).re : ℂ) • v + A i v‖ ^ 2 =
      (k i).re ^ 2 * ‖v‖ ^ 2 + 2 * ((k i).re * (⟪v, A i v⟫_ℂ).re) + ‖A i v‖ ^ 2 := by
    rw [@norm_add_sq ℂ, norm_smul, mul_pow, Complex.norm_real, Real.norm_eq_abs, sq_abs, inner_smul_left]
    simp
  have hAA : ⟪v, A i (A i v)⟫_ℂ = ((‖A i v‖ ^ 2 : ℝ) : ℂ) := by
    rw [← hA i v (A i v), inner_self_eq_norm_sq_to_K]; norm_cast
  have hvv : ⟪v, v⟫_ℂ = ((‖v‖ ^ 2 : ℝ) : ℂ) := by rw [inner_self_eq_norm_sq_to_K]; norm_cast
  rw [hn]
  simp only [smul_add, map_add, map_smul, inner_add_right, inner_smul_right, hAA, hvv, Complex.add_re, Complex.mul_re,
    Complex.mul_im, Complex.ofReal_re, Complex.ofReal_im, hreal i]
  ring

variable [FiniteDimensional ℂ V]

/-- **The gap.**  When no direction of `V` is kept by every part of `A`, the size of `D` has one least value `m² > 0`
over all real waves. -/
theorem gap {A : ι → V →ₗ[ℂ] V} (hA : ¬ Common A) :
    ∃ m : ℝ, 0 < m ∧ ∀ (p : ι → ℝ) (v : V), m ^ 2 * ‖v‖ ^ 2 ≤ size A p v := by
  classical
  have hc : ∀ i, Continuous (A i) := fun i => (A i).continuous_of_finiteDimensional
  by_cases hV : Subsingleton V
  · exact ⟨1, one_pos, fun p v => by
      rw [Subsingleton.elim v 0]; simp [size]⟩
  rw [not_subsingleton_iff_nontrivial] at hV
  have hι : Nonempty ι := by
    by_contra h
    rw [not_nonempty_iff] at h
    obtain ⟨v, hv⟩ := exists_ne (0 : V)
    exact hA ⟨v, hv, fun i => h.elim i⟩
  -- the part of `A i v` across `v`, which no choice of `p` can cancel
  let g : V → ℝ := fun v => ∑ i, ‖A i v - ⟪v, A i v⟫_ℂ • v‖ ^ 2
  have hg : Continuous g := by
    refine continuous_finsetSum _ fun i _ => ?_
    have := hc i
    fun_prop
  have : ProperSpace V := FiniteDimensional.proper ℂ V
  let _ : NormedSpace ℝ V := NormedSpace.restrictScalars ℝ ℂ V
  obtain ⟨u, hu, hmin⟩ := (isCompact_sphere (0 : V) 1).exists_isMinOn
    (NormedSpace.sphere_nonempty.2 zero_le_one) hg.continuousOn
  have hu1 : ‖u‖ = 1 := by simpa using hu
  have hu0 : u ≠ 0 := by rintro rfl; simp at hu1
  have hpos : 0 < g u := by
    refine lt_of_le_of_ne (Finset.sum_nonneg fun i _ => by positivity) fun h0 => hA ⟨u, hu0, fun i => ⟨⟪u, A i u⟫_ℂ, ?_⟩⟩
    have := (Finset.sum_eq_zero_iff_of_nonneg fun i _ => by positivity).1 h0.symm i (Finset.mem_univ i)
    exact sub_eq_zero.1 (norm_eq_zero.1 (pow_eq_zero_iff two_ne_zero |>.1 this))
  -- on a unit vector, the size is at least `g`
  have key : ∀ (p : ι → ℝ) (w : V), ‖w‖ = 1 → g w ≤ size A p w := by
    intro p w hw
    refine Finset.sum_le_sum fun i _ => ?_
    have hww : ⟪w, w⟫_ℂ = 1 := by rw [inner_self_eq_norm_sq_to_K, hw]; simp
    have horth : ⟪A i w - ⟪w, A i w⟫_ℂ • w, ((p i : ℂ) + ⟪w, A i w⟫_ℂ) • w⟫_ℂ = 0 := by
      rw [inner_smul_right, inner_sub_left, inner_smul_left, hww, inner_conj_symm]; simp
    have hsplit : (p i : ℂ) • w + A i w =
        (A i w - ⟪w, A i w⟫_ℂ • w) + ((p i : ℂ) + ⟪w, A i w⟫_ℂ) • w := by module
    rw [hsplit, @norm_add_sq ℂ, horth]
    simp only [map_zero, mul_zero, add_zero]
    exact le_add_of_nonneg_right (by positivity)
  refine ⟨Real.sqrt (g u), Real.sqrt_pos.2 hpos, fun p v => ?_⟩
  rw [Real.sq_sqrt hpos.le]
  by_cases hv : v = 0
  · subst hv; simp [size]
  have hn : ‖v‖ ≠ 0 := norm_ne_zero_iff.2 hv
  let w : V := ((‖v‖⁻¹ : ℝ) : ℂ) • v
  have hw : ‖w‖ = 1 := by
    simp only [w, norm_smul, Complex.norm_real, norm_inv, norm_norm]
    exact inv_mul_cancel₀ hn
  have h1 : g u ≤ size A p w := (hmin (by simpa using hw)).trans (key p w hw)
  have h2 : size A p w = (‖v‖⁻¹) ^ 2 * size A p v := by
    simp only [size, Finset.mul_sum]
    refine Finset.sum_congr rfl fun i _ => ?_
    have : (p i : ℂ) • w + A i w = ((‖v‖⁻¹ : ℝ) : ℂ) • ((p i : ℂ) • v + A i v) := by
      simp only [w, map_smul]; module
    rw [this, norm_smul, mul_pow, Complex.norm_real, Real.norm_eq_abs, sq_abs]
  rw [h2] at h1
  calc g u * ‖v‖ ^ 2 ≤ (‖v‖⁻¹ ^ 2 * size A p v) * ‖v‖ ^ 2 := by gcongr
    _ = size A p v := by field_simp

/-- **Every solution has a stretch, and it is at least `m`.**  If `D·D` is 0 on the wave with the complex numbers `k`,
then `|Im k| ≥ m`. -/
theorem stretch {A : ι → V →ₗ[ℂ] V} (hA : ∀ i, (A i).IsSymmetric) (hC : ¬ Common A) :
    ∃ m : ℝ, 0 < m ∧ ∀ (k : ι → ℂ) (v : V), v ≠ 0 → DD A k v = 0 → m ^ 2 ≤ ∑ i, (k i).im ^ 2 := by
  obtain ⟨m, hm, h⟩ := gap hC
  refine ⟨m, hm, fun k v hv h0 => ?_⟩
  have h1 := re_inner_DD hA k v
  rw [h0, inner_zero_right, Complex.zero_re] at h1
  have h2 := h (fun i => (k i).re) v
  have hv2 : 0 < ‖v‖ ^ 2 := pow_pos (norm_pos_iff.2 hv) 2
  exact le_of_mul_le_mul_right (by linarith) hv2

omit [FiniteDimensional ℂ V] in
/-- A common direction carries a wave that only turns. -/
theorem turn {A : ι → V →ₗ[ℂ] V} (hA : ∀ i, (A i).IsSymmetric) (hC : Common A) :
    ∃ (k : ι → ℂ) (v : V), v ≠ 0 ∧ DD A k v = 0 ∧ ∀ i, (k i).im = 0 := by
  obtain ⟨v, hv, h⟩ := hC
  choose c hc using h
  refine ⟨fun i => -c i, v, hv, ?_, fun i => ?_⟩
  · refine Finset.sum_eq_zero fun i _ => ?_
    simp [hc i]
  · have h1 := hA i v v
    rw [hc i, inner_smul_left, inner_smul_right] at h1
    have h2 := mul_right_cancel₀ (inner_self_ne_zero.2 hv) h1
    have h3 := Complex.conj_eq_iff_im.1 h2
    simp [h3]

/-- **Every solution stretches exactly when the parts of `A` share no direction.** -/
theorem all_stretch_iff {A : ι → V →ₗ[ℂ] V} (hA : ∀ i, (A i).IsSymmetric) :
    (∀ (k : ι → ℂ) (v : V), v ≠ 0 → DD A k v = 0 → ∃ i, (k i).im ≠ 0) ↔ ¬ Common A := by
  constructor
  · intro h hC
    obtain ⟨k, v, hv, h0, hk⟩ := turn hA hC
    obtain ⟨i, hi⟩ := h k v hv h0
    exact hi (hk i)
  · intro hC k v hv h0
    obtain ⟨m, hm, h⟩ := stretch hA hC
    by_contra hk
    push Not at hk
    have := h k v hv h0
    simp only [hk] at this
    have := pow_pos hm 2
    simp_all

/-- **Stretch only.**  Let the wave have real numbers `p` along the field and the number `w` in one further direction
where `A` is 0.  Then `w` is imaginary, for every `p`, and `|w| ≥ m`. -/
theorem stretch_only {A : ι → V →ₗ[ℂ] V} (hA : ∀ i, (A i).IsSymmetric) (hC : ¬ Common A) :
    ∃ m : ℝ, 0 < m ∧ ∀ (p : ι → ℝ) (w : ℂ) (v : V), v ≠ 0 → w ^ 2 • v + DD A (fun i => (p i : ℂ)) v = 0 →
      w.re = 0 ∧ m ^ 2 ≤ w.im ^ 2 := by
  obtain ⟨m, hm, h⟩ := gap hC
  refine ⟨m, hm, fun p w v hv h0 => ?_⟩
  have hD : ⟪v, DD A (fun i => (p i : ℂ)) v⟫_ℂ = ((size A p v : ℝ) : ℂ) := by
    simp only [DD, size, inner_sum, Complex.ofReal_sum]
    refine Finset.sum_congr rfl fun i _ => ?_
    have : ⟪v, (p i : ℂ) • ((p i : ℂ) • v + A i v) + A i ((p i : ℂ) • v + A i v)⟫_ℂ =
        ⟪(p i : ℂ) • v + A i v, (p i : ℂ) • v + A i v⟫_ℂ := by
      rw [inner_add_right, ← hA i v, inner_smul_right, inner_add_left (𝕜 := ℂ) ((p i : ℂ) • v), inner_smul_left]
      simp
    rw [this, inner_self_eq_norm_sq_to_K]; norm_cast
  have hvv : ⟪v, v⟫_ℂ = ((‖v‖ ^ 2 : ℝ) : ℂ) := by rw [inner_self_eq_norm_sq_to_K]; norm_cast
  have h1 := congrArg (fun x => ⟪v, x⟫_ℂ) h0
  simp only [inner_add_right, inner_smul_right, inner_zero_right, hD, hvv] at h1
  have hre := congrArg Complex.re h1
  have him := congrArg Complex.im h1
  simp only [pow_two w, Complex.add_re, Complex.add_im, Complex.mul_re, Complex.mul_im, Complex.ofReal_re,
    Complex.ofReal_im, Complex.zero_re, Complex.zero_im] at hre him
  have hv2 : 0 < ‖v‖ ^ 2 := pow_pos (norm_pos_iff.2 hv) 2
  have hs := h p v
  have him' : w.re * w.im = 0 := by
    have : (w.re * w.im) * ‖v‖ ^ 2 = 0 := by linarith
    exact (mul_eq_zero.1 this).resolve_right hv2.ne'
  have hle : m ^ 2 ≤ w.im ^ 2 - w.re ^ 2 := le_of_mul_le_mul_right (by linarith) hv2
  have hmm := pow_pos hm 2
  rcases mul_eq_zero.1 him' with h' | h'
  · exact ⟨h', by rw [h'] at hle; linarith⟩
  · rw [h'] at hle; nlinarith [sq_nonneg w.re]

/-! ### The geometric square in the plane, with the curvature kept -/

/-- `D = e₁ (k₁ + A₁) + e₂ (k₂ + A₂)` in the plane, with `e₁ = (0, 1; 1, 0)` and `e₂ = (0, -i; i, 0)`. -/
def plane (A₁ A₂ : V →ₗ[ℂ] V) (k₁ k₂ : ℝ) (u : V × V) : V × V :=
  (((k₁ : ℂ) • u.2 + A₁ u.2) - Complex.I • ((k₂ : ℂ) • u.2 + A₂ u.2),
   ((k₁ : ℂ) • u.1 + A₁ u.1) + Complex.I • ((k₂ : ℂ) • u.1 + A₂ u.1))

/-- **With the curvature kept there is always a wave that only turns**, in the plane: for every constant `A`, some real
wave has the number 0. -/
theorem plane_zero_wave [Nontrivial V] (A₁ A₂ : V →ₗ[ℂ] V) :
    ∃ (k₁ k₂ : ℝ) (u : V × V), u ≠ 0 ∧ plane A₁ A₂ k₁ k₂ u = 0 := by
  obtain ⟨c, hc⟩ := Module.End.exists_eigenvalue (K := ℂ) (V := V) (A₁ + Complex.I • A₂)
  obtain ⟨v, hv⟩ := hc.exists_hasEigenvector
  have h : A₁ v + Complex.I • A₂ v = c • v := by simpa using hv.apply_eq_smul
  refine ⟨-c.re, -c.im, (v, 0), fun h0 => hv.2 (congrArg Prod.fst h0), ?_⟩
  have h2 : (((-c.re : ℝ) : ℂ) • v + A₁ v) + Complex.I • (((-c.im : ℝ) : ℂ) • v + A₂ v) = 0 := by
    have e : (((-c.re : ℝ) : ℂ) • v + A₁ v) + Complex.I • (((-c.im : ℝ) : ℂ) • v + A₂ v) =
        (A₁ v + Complex.I • A₂ v) - ((c.re : ℂ) + c.im * Complex.I) • v := by
      push_cast; module
    rw [e, Complex.re_add_im, h, sub_self]
  simp only [plane, map_zero, smul_zero, add_zero, sub_zero, h2, Prod.mk_zero_zero]

/-! ### The doublet of SU(2) -/

/-- The three directions of SU(2), with `r` a root of -1. -/
def s {F : Type*} [Field F] (r : F) : Fin 3 → Matrix (Fin 2) (Fin 2) F := ![!![0, 1; 1, 0], !![0, -r; r, 0], !![1, 0; 0, -1]]

/-- **The doublet with `A i = a σ i`**: `t` is the square of the wave number in a further direction, where `A` is 0.
At `k = 0` the equation is `(t + 3 a²)² = 0`, so that number is `±√-3 a`. -/
theorem doublet {F : Type*} [Field F] {r : F} (hr : r ^ 2 = -1) (a t : F) (k : Fin 3 → F) :
    (t • (1 : Matrix (Fin 2) (Fin 2) F) + ∑ j, (k j • 1 + a • s r j) * (k j • 1 + a • s r j)).det =
      (k 0 ^ 2 + k 1 ^ 2 + k 2 ^ 2 + t + 3 * a ^ 2) ^ 2 - 4 * a ^ 2 * (k 0 ^ 2 + k 1 ^ 2 + k 2 ^ 2) := by
  have h : t • (1 : Matrix (Fin 2) (Fin 2) F) + ∑ j, (k j • 1 + a • s r j) * (k j • 1 + a • s r j) =
      !![k 0 ^ 2 + k 1 ^ 2 + k 2 ^ 2 + t + 3 * a ^ 2 + 2 * a * k 2, 2 * a * (k 0 - r * k 1);
         2 * a * (k 0 + r * k 1), k 0 ^ 2 + k 1 ^ 2 + k 2 ^ 2 + t + 3 * a ^ 2 - 2 * a * k 2] := by
    ext x y
    fin_cases x <;> fin_cases y <;>
      simp [s, Fin.sum_univ_three, Matrix.mul_apply, Fin.sum_univ_two] <;>
      first | ring1 | linear_combination (-a ^ 2) * hr
  rw [h, Matrix.det_fin_two_of]
  linear_combination (4 * a ^ 2 * k 1 ^ 2) * hr

end Stretch
