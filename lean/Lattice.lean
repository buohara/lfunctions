import Mathlib.Analysis.Fourier.AddCircleMulti
import Mathlib.Analysis.SpecialFunctions.Gaussian.FourierTransform
import Mathlib.Algebra.Module.ZLattice.Summable
import Mathlib.MeasureTheory.Measure.Lebesgue.EqHaar

open MeasureTheory Set Filter Topology UnitAddTorus Module
open scoped Real

set_option linter.unusedSectionVars false

namespace Lattice

variable {ι : Type*} [Fintype ι]

/-- The unit cube, moved by `n`. -/
def cube (n : ι → ℤ) : Set (ι → ℝ) := {x | ∀ i, x i ∈ Ioc (n i : ℝ) (n i + 1)}

/-- A whole-number vector as a vector. -/
def int (n : ι → ℤ) : ι → ℝ := fun i => n i

lemma measurableSet_cube (n : ι → ℤ) : MeasurableSet (cube n) := by
  have : cube n = Set.pi univ fun i => Ioc (n i : ℝ) (n i + 1) := by ext; simp [cube]
  rw [this]; exact MeasurableSet.univ_pi fun _ => measurableSet_Ioc

lemma mem_cube_iff (n : ι → ℤ) (x : ι → ℝ) : x ∈ cube n ↔ n = fun i => ⌈x i⌉ - 1 := by
  constructor
  · intro h; funext i
    have := (Int.ceil_eq_iff (a := x i) (z := n i + 1)).2 ⟨by push_cast; linarith [(h i).1], by push_cast; exact (h i).2⟩
    omega
  · rintro rfl i
    have h1 := Int.ceil_lt_add_one (x i); have h2 := Int.le_ceil (x i)
    constructor <;> push_cast <;> linarith

lemma iUnion_cube : (⋃ n : ι → ℤ, cube n) = univ :=
  eq_univ_of_forall fun x => mem_iUnion.2 ⟨_, (mem_cube_iff _ x).2 rfl⟩

lemma disjoint_cube : Pairwise (Function.onFun Disjoint (cube (ι := ι))) := fun m n h =>
  Set.disjoint_left.2 fun x hm hn => h (((mem_cube_iff m x).1 hm).trans ((mem_cube_iff n x).1 hn).symm)

/-- The whole space is the cube moved by every `n`. -/
lemma hasSum_cube {f : (ι → ℝ) → ℂ} (hf : Integrable f) :
    HasSum (fun n : ι → ℤ => ∫ x in cube 0, f (x + int n)) (∫ x, f x) := by
  have h := hasSum_integral_iUnion (μ := volume) (f := f) measurableSet_cube disjoint_cube hf.integrableOn
  rw [iUnion_cube, setIntegral_univ] at h
  refine h.congr_fun fun n => ?_
  have hp : cube 0 = (fun x : ι → ℝ => x + int n) ⁻¹' cube n := by
    ext x; simp only [cube, int, mem_ofPred_eq, mem_preimage, Pi.add_apply, Pi.zero_apply, Int.cast_zero, zero_add, mem_Ioc]
    refine forall_congr' fun i => ?_
    constructor <;> rintro ⟨h1, h2⟩ <;> constructor <;> linarith
  rw [hp, (measurePreserving_add_right volume (int n)).setIntegral_preimage_emb
    (measurableEmbedding_addRight (int n))]

/-- The point of the torus below `x`. -/
def proj (x : ι → ℝ) : UnitAddTorus ι := fun i => (x i : UnitAddCircle)

lemma proj_add_int (x : ι → ℝ) (n : ι → ℤ) : proj (x + int n) = proj x := by
  funext i; simp [proj, int]

/-- The character `m` on the torus, `exp(2πi m·x)`. -/
lemma mFourier_proj (m : ι → ℤ) (x : ι → ℝ) :
    mFourier m (proj x) = Complex.exp (2 * π * Complex.I * ∑ i, (m i : ℂ) * x i) := by
  simp only [mFourier, proj, ContinuousMap.coe_mk, AddCircle.fourier_coe_apply]
  rw [← Complex.exp_sum, Finset.mul_sum]
  congr 1; refine Finset.sum_congr rfl fun i _ => ?_
  simp; ring

/-- **Poisson summation in any number of dimensions.**  `f` is continuous and integrable, its translates are summable
locally uniformly, and its Fourier transform is summable on whole numbers. -/
theorem poisson {f : (ι → ℝ) → ℂ} (hc : Continuous f) (hi : Integrable f)
    (hloc : ∀ R : ℝ, ∃ u : (ι → ℤ) → ℝ, Summable u ∧ ∀ x, ‖x‖ < R → ∀ n, ‖f (x + int n)‖ ≤ u n)
    (hF : Summable fun m : ι → ℤ => ∫ y, mFourier (-m) (proj y) * f y) (x : ι → ℝ) :
    ∑' n : ι → ℤ, f (x + int n) = ∑' m : ι → ℤ, (∫ y, mFourier (-m) (proj y) * f y) * mFourier m (proj x) := by
  set P : (ι → ℝ) → ℂ := fun x => ∑' n : ι → ℤ, f (x + int n) with hP
  have hPc : Continuous P := by
    rw [continuous_iff_continuousAt]; intro x
    obtain ⟨u, hu, hb⟩ := hloc (‖x‖ + 1)
    have : ContinuousOn P (Metric.ball 0 (‖x‖ + 1)) := by
      refine continuousOn_tsum (fun n => (hc.comp (continuous_id.add continuous_const)).continuousOn) hu ?_
      intro n y hy; exact hb y (by simpa using hy) n
    exact this.continuousAt (Metric.isOpen_ball.mem_nhds (by simp))
  have hper : ∀ x y, proj x = proj y → P x = P y := by
    intro x y h
    have : ∃ k : ι → ℤ, x = y + int k := by
      have h' : ∀ i, ∃ k : ℤ, x i = y i + k := by
        intro i
        have := congrFun h i
        obtain ⟨k, hk⟩ := QuotientAddGroup.eq_iff_sub_mem.1 this
        exact ⟨k, by simp at hk; linarith⟩
      choose k hk using h'
      exact ⟨k, funext hk⟩
    obtain ⟨k, rfl⟩ := this
    simp only [hP]
    rw [← (Equiv.addLeft k).tsum_eq fun n => f (y + int n)]
    refine tsum_congr fun n => congrArg f ?_
    funext i; simp [int]; ring
  have hq : IsOpenQuotientMap (proj (ι := ι)) :=
    IsOpenQuotientMap.piMap fun _ => QuotientAddGroup.isOpenQuotientMap_mk
  let G : C(UnitAddTorus ι, ℂ) :=
    ⟨fun t => P (Function.surjInv hq.surjective t), by
      rw [hq.isQuotientMap.continuous_iff]
      convert hPc using 1
      funext y; exact hper _ _ (Function.surjInv_eq hq.surjective _)⟩
  have hG : ∀ y, G (proj y) = P y := fun y => hper _ _ (Function.surjInv_eq hq.surjective _)
  have hcoef : ∀ m, mFourierCoeff G m = ∫ y, mFourier (-m) (proj y) * f y := by
    intro m
    have hproj : Continuous (proj (ι := ι)) := hq.continuous
    have hint : Integrable fun y => mFourier (-m) (proj y) * f y := by
      refine hi.bdd_mul ((mFourier (-m)).continuous.comp hproj).aestronglyMeasurable (c := 1) (ae_of_all _ fun y => ?_)
      exact ((mFourier (-m)).norm_coe_le_norm _).trans mFourier_norm.le
    rw [mFourierCoeff_eq_integral _ _ 0]
    have hs : {x : ι → ℝ | ∀ i, x i ∈ Ioc ((0 : ι → ℝ) i) ((0 : ι → ℝ) i + 1)} = cube 0 := by ext; simp [cube]
    rw [hs, ← (hasSum_cube hint).tsum_eq]
    have hsw : ∀ y, mFourier (-m) (fun i => (y i : UnitAddCircle)) • G (fun i => (y i : UnitAddCircle)) =
        ∑' n : ι → ℤ, mFourier (-m) (proj (y + int n)) * f (y + int n) := by
      intro y
      change mFourier (-m) (proj y) • G (proj y) = _
      rw [hG, smul_eq_mul, hP, ← tsum_mul_left]
      simp_rw [proj_add_int]
    simp_rw [hsw]
    refine (integral_tsum_of_summable_integral_norm (fun n => ?_) ?_).symm
    · exact (hint.comp_add_right (int n)).integrableOn
    · have hn : Integrable fun y => ((‖mFourier (-m) (proj y) * f y‖ : ℝ) : ℂ) := hint.norm.ofReal
      have := (hasSum_cube hn).summable
      simp_rw [integral_complex_ofReal] at this
      exact Complex.summable_ofReal.1 this
  have hsum := hasSum_mFourier_series_apply_of_summable (f := G) (by rw [show mFourierCoeff ⇑G = _ from funext hcoef]; exact hF) (proj x)
  rw [hG] at hsum
  simp_rw [hcoef, smul_eq_mul] at hsum
  exact hsum.tsum_eq.symm


/-! ## A lattice and its dual -/

variable {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V] [FiniteDimensional ℝ V]
  [MeasurableSpace V] [BorelSpace V]

local notation "⟪" x ", " y "⟫" => inner ℝ x y

/-- The point of the lattice of `b` with whole-number coordinates `n`. -/
noncomputable def pt (b : Basis ι ℝ V) (n : ι → ℤ) : V := ∑ i, (n i : ℝ) • b i

open Classical in
/-- `c` is the dual of `b`: the pairing of the two lattices is a whole number. -/
def IsDual (c b : Basis ι ℝ V) : Prop := ∀ i j, ⟪c i, b j⟫ = if i = j then 1 else 0

/-- The volume of the cell of the lattice. -/
noncomputable def cell (b : Basis ι ℝ V) : ℝ := volume.real (parallelepiped ℝ b)

/-- Coordinates to vectors. -/
noncomputable def T (b : Basis ι ℝ V) : (ι → ℝ) ≃L[ℝ] V := b.equivFun.symm.toContinuousLinearEquiv

omit [MeasurableSpace V] [BorelSpace V] in
lemma T_apply (b : Basis ι ℝ V) (y : ι → ℝ) : T b y = ∑ i, y i • b i := by
  simp [T, Basis.equivFun_symm_apply]

omit [MeasurableSpace V] [BorelSpace V] in
lemma T_int (b : Basis ι ℝ V) (n : ι → ℤ) : T b (int n) = pt b n := by rw [T_apply]; rfl

omit [MeasurableSpace V] [BorelSpace V] in
/-- **The pairing** of a character and a cocharacter is a whole number. -/
theorem pairing {c b : Basis ι ℝ V} (h : IsDual c b) (m n : ι → ℤ) :
    ⟪pt c m, pt b n⟫ = ((∑ i, m i * n i : ℤ) : ℝ) := by
  classical
  simp only [pt, sum_inner, inner_sum, real_inner_smul_left, real_inner_smul_right, h _ _]
  push_cast
  refine Finset.sum_congr rfl fun i _ => ?_
  simp [mul_comm]

omit [MeasurableSpace V] [BorelSpace V] in
lemma inner_T {c b : Basis ι ℝ V} (h : IsDual c b) (m : ι → ℤ) (y : ι → ℝ) :
    ⟪pt c m, T b y⟫ = ∑ i, (m i : ℝ) * y i := by
  classical
  rw [T_apply]
  simp only [pt, sum_inner, inner_sum, real_inner_smul_left, real_inner_smul_right, h _ _]
  refine Finset.sum_congr rfl fun i _ => ?_
  simp [mul_comm]

lemma map_volume (b : Basis ι ℝ V) : Measure.map (T b) volume = b.addHaar := by
  rw [← addHaarMeasure_eq_volume_pi]
  have h := (Pi.basisFun ℝ ι).map_addHaar (T b)
  have e : (Pi.basisFun ℝ ι).map (T b).toLinearEquiv = b := by
    classical
    ext i; simp [T, Pi.single_apply]
  rw [e, Basis.addHaar_def] at h
  convert h using 3
  ext x; simp [TopologicalSpace.PositiveCompacts.piIcc01, parallelepiped_basisFun, Set.pi, Set.mem_Icc, Pi.le_def, forall_and]

lemma volume_eq (b : Basis ι ℝ V) : (volume : Measure V) = volume (parallelepiped ℝ b) • b.addHaar := by
  have := Measure.addHaarMeasure_unique (volume : Measure V) b.parallelepiped
  rwa [← Basis.addHaar_def, Basis.coe_parallelepiped] at this

lemma cell_ne_top (b : Basis ι ℝ V) : volume (parallelepiped ℝ b) ≠ ⊤ := by
  rw [← Basis.coe_parallelepiped]; exact b.parallelepiped.isCompact.measure_ne_top

lemma cell_ne_zero (b : Basis ι ℝ V) : volume (parallelepiped ℝ b) ≠ 0 := by
  intro h
  have := volume_eq b
  rw [h, zero_smul] at this
  exact (NeZero.ne (volume : Measure V)) this

lemma measurableEmbedding_T (b : Basis ι ℝ V) : MeasurableEmbedding (T b) := (T b).toHomeomorph.measurableEmbedding

/-- Change of variables from coordinates to the space. -/
lemma integral_T (b : Basis ι ℝ V) (f : V → ℂ) : (cell b : ℂ) * ∫ y, f (T b y) = ∫ v, f v := by
  rw [← (measurableEmbedding_T b).integral_map (μ := volume), map_volume]
  conv_rhs => rw [volume_eq b, integral_smul_measure]
  simp [cell, Measure.real]

lemma integrable_T (b : Basis ι ℝ V) {f : V → ℂ} (hf : Integrable f) : Integrable fun y => f (T b y) := by
  have h : Integrable f b.addHaar := by
    rw [volume_eq b] at hf
    exact (integrable_smul_measure (cell_ne_zero b) (cell_ne_top b)).1 hf
  rw [← map_volume b] at h
  exact ((measurableEmbedding_T b).integrable_map_iff).1 h

/-- **Characters and cocharacters, for any lattice.**  `c` is dual to `b`, and `f` is any function for which both sums
make sense.  The sum of `f` over the lattice of `b` is the sum of its Fourier transform over the dual lattice. -/
theorem poisson_lattice {c b : Basis ι ℝ V} (h : IsDual c b) {f : V → ℂ} (hc : Continuous f) (hi : Integrable f)
    (hloc : ∀ R : ℝ, ∃ u : (ι → ℤ) → ℝ, Summable u ∧ ∀ x, ‖x‖ < R → ∀ n, ‖f (x + pt b n)‖ ≤ u n)
    (hF : Summable fun m : ι → ℤ => FourierTransform.fourier f (pt c m)) (x : V) :
    (cell b : ℂ) * ∑' n : ι → ℤ, f (x + pt b n) =
      ∑' m : ι → ℤ, FourierTransform.fourier f (pt c m) * Complex.exp (2 * π * Complex.I * ⟪pt c m, x⟫) := by
  have hne : (cell b : ℂ) ≠ 0 := by
    rw [cell, Measure.real, Ne, Complex.ofReal_eq_zero, ENNReal.toReal_eq_zero_iff, not_or]
    exact ⟨cell_ne_zero b, cell_ne_top b⟩
  have hco : ∀ m : ι → ℤ, (cell b : ℂ) * ∫ y, mFourier (-m) (proj y) * f (T b y) = FourierTransform.fourier f (pt c m) := by
    intro m
    rw [Real.fourier_eq', ← integral_T b]
    congr 1; refine integral_congr_ae (ae_of_all _ fun y => ?_)
    simp only [smul_eq_mul]
    rw [mFourier_proj, real_inner_comm, inner_T h]
    congr 2; push_cast; simp only [Pi.neg_apply, Int.cast_neg, neg_mul, Finset.sum_neg_distrib]; ring
  have key := poisson (f := fun y => f (T b y)) (hc.comp (T b).continuous) (integrable_T b hi) (by
      intro R
      obtain ⟨u, hu, hb⟩ := hloc (‖(T b : (ι → ℝ) →L[ℝ] V)‖ * |R| + 1)
      refine ⟨u, hu, fun y hy n => ?_⟩
      have : ‖T b y‖ < ‖(T b : (ι → ℝ) →L[ℝ] V)‖ * |R| + 1 := by
        have h1 := (T b : (ι → ℝ) →L[ℝ] V).le_opNorm y
        have h2 : ‖(T b : (ι → ℝ) →L[ℝ] V)‖ * ‖y‖ ≤ ‖(T b : (ι → ℝ) →L[ℝ] V)‖ * |R| :=
          mul_le_mul_of_nonneg_left (hy.le.trans (le_abs_self R)) (norm_nonneg _)
        simp only [ContinuousLinearEquiv.coe_coe] at h1; linarith
      simpa [map_add, T_int] using hb _ this n)
    (by
      refine (summable_mul_left_iff hne).1 ?_
      simpa only [hco] using hF) ((T b).symm x)
  simp only [map_add, T_int, ContinuousLinearEquiv.apply_symm_apply] at key
  rw [key, ← tsum_mul_left]
  refine tsum_congr fun m => ?_
  rw [← mul_assoc, hco, mFourier_proj]
  congr 2
  have := inner_T h m ((T b).symm x)
  rw [ContinuousLinearEquiv.apply_symm_apply] at this
  rw [this]; push_cast; rfl

omit [MeasurableSpace V] [BorelSpace V] in
/-- Every lattice has a dual. -/
theorem exists_dual (b : Basis ι ℝ V) : ∃ c : Basis ι ℝ V, IsDual c b := by
  classical
  let B : LinearMap.BilinForm ℝ V := innerₗ V
  have hB : B.Nondegenerate := by
    refine ⟨fun x h => ?_, fun x h => ?_⟩ <;> exact inner_self_eq_zero.1 (h x)
  refine ⟨B.dualBasis hB b, fun i j => ?_⟩
  have := LinearMap.BilinForm.apply_dualBasis_left hB b i j
  simpa [B, eq_comm] using this

end Lattice

#print axioms Lattice.poisson
#print axioms Lattice.pairing
#print axioms Lattice.exists_dual
#print axioms Lattice.poisson_lattice
