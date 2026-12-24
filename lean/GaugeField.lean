import OneOperator
import Mathlib.LinearAlgebra.FiniteDimensional.Lemmas

/-!
# Any derivative, any gauge field

`d₀` is any coboundary, `a` is any gauge field (any linear map), and `d = d₀ + a`.
Nothing is assumed about `a`: it need not commute with anything, and the field `F` need not vanish.
-/

open LinearMap Module

namespace GaugeField

variable {𝕜 V W : Type*} [RCLike 𝕜]
  [NormedAddCommGroup V] [InnerProductSpace 𝕜 V] [FiniteDimensional 𝕜 V]
  [NormedAddCommGroup W] [InnerProductSpace 𝕜 W] [FiniteDimensional 𝕜 W]

/-- The field `F = d ∘ d`. -/
def F (d : V →ₗ[𝕜] V) : V →ₗ[𝕜] V := d ∘ₗ d

omit [FiniteDimensional 𝕜 V] in
/-- **The field from the gauge field**: `F = (d₀ a + a d₀) + a a`, the `∇∧A + A∧A` of the README. -/
theorem field_eq (d₀ a : V →ₗ[𝕜] V) (h : d₀ ∘ₗ d₀ = 0) :
    F (d₀ + a) = (d₀ ∘ₗ a + a ∘ₗ d₀) + a ∘ₗ a := by
  ext ψ
  have : d₀ (d₀ ψ) = 0 := LinearMap.congr_fun h ψ
  simp [F, this]; abel

/-- A change of gauge `g`. -/
def gauge (g : V ≃ₗᵢ[𝕜] V) (d : V →ₗ[𝕜] V) : V →ₗ[𝕜] V :=
  g.toLinearEquiv.toLinearMap ∘ₗ d ∘ₗ g.symm.toLinearEquiv.toLinearMap

omit [FiniteDimensional 𝕜 V] in
/-- The field turns with the gauge. -/
theorem field_gauge (g : V ≃ₗᵢ[𝕜] V) (d : V →ₗ[𝕜] V) : F (gauge g d) = gauge g (F d) := by
  ext ψ; simp [F, gauge]

/-- The boundary half turns with the gauge as well. -/
theorem adjoint_gauge (g : V ≃ₗᵢ[𝕜] V) (d : V →ₗ[𝕜] V) : adjoint (gauge g d) = gauge g (adjoint d) := by
  symm
  rw [LinearMap.eq_adjoint_iff]
  intro x y
  have h1 := g.inner_map_map (adjoint d (g.symm x)) (g.symm y)
  have h2 := g.inner_map_map (g.symm x) (d (g.symm y))
  simp only [LinearIsometryEquiv.apply_symm_apply] at h1 h2
  simp only [gauge, LinearMap.comp_apply, LinearEquiv.coe_toLinearMap, LinearIsometryEquiv.coe_toLinearEquiv]
  rw [h1, h2, adjoint_inner_left]

/-- **Gauge invariance**: every level `μ` of `D`, for any field, is carried to the same level. -/
theorem level_gauge (g : V ≃ₗᵢ[𝕜] V) (d : V →ₗ[𝕜] V) (μ : 𝕜) (ψ : V) :
    OneOperator.D (gauge g d) (g ψ) = μ • g ψ ↔ OneOperator.D d ψ = μ • ψ := by
  have : OneOperator.D (gauge g d) (g ψ) = g (OneOperator.D d ψ) := by
    rw [OneOperator.D, adjoint_gauge]; simp [gauge, OneOperator.D]
  rw [this, ← map_smul, g.injective.eq_iff]

/-- **What survives any field.**  `T : V → W` is the part of `D` from even to odd grades, with the gauge field in it.
The number of solutions of `T ψ = 0` minus that of its mirror is the same whole number for every `T`. -/
theorem index (T : V →ₗ[𝕜] W) :
    (finrank 𝕜 (ker T) : ℤ) - finrank 𝕜 (ker (adjoint T)) = finrank 𝕜 V - finrank 𝕜 W := by
  have h1 := T.finrank_range_add_finrank_ker
  have h2 : ker (adjoint T) = (range T)ᗮ := by
    ext w
    rw [mem_ker, Submodule.mem_orthogonal]
    constructor
    · rintro h _ ⟨v, rfl⟩; rw [← adjoint_inner_right, h, inner_zero_right]
    · intro h
      refine ext_inner_left 𝕜 fun v => ?_
      rw [adjoint_inner_right, inner_zero_right]; exact h _ ⟨v, rfl⟩
  have h3 := (range T).finrank_add_finrank_orthogonal
  rw [h2]; omega

/-- Adding any gauge field `a` leaves that number unchanged. -/
theorem index_gauge_field (T a : V →ₗ[𝕜] W) :
    (finrank 𝕜 (ker (T + a)) : ℤ) - finrank 𝕜 (ker (adjoint (T + a))) =
      finrank 𝕜 (ker T) - finrank 𝕜 (ker (adjoint T)) := by rw [index, index]

/-- Solutions at level `μ`. -/
abbrev Level (S : V →ₗ[𝕜] V) (μ : 𝕜) : Submodule 𝕜 V := ker (S - μ • LinearMap.id)

/-- **Levels come in pairs.**  Away from zero, `T` carries the levels of `T† T` onto those of `T T†`, for any field. -/
noncomputable def pair (T : V →ₗ[𝕜] W) {μ : 𝕜} (hμ : μ ≠ 0) :
    Level (adjoint T ∘ₗ T) μ ≃ₗ[𝕜] Level (T ∘ₗ adjoint T) μ :=
  LinearEquiv.ofLinearMap
    (T.restrict fun ψ h => by
      have h' : adjoint T (T ψ) = μ • ψ := by simpa [sub_eq_zero] using h
      simp [h'])
    (μ⁻¹ • (adjoint T).restrict fun ψ h => by
      have h' : T (adjoint T ψ) = μ • ψ := by simpa [sub_eq_zero] using h
      simp [h'])
    (by
      ext ⟨ψ, h⟩
      have h' : T (adjoint T ψ) = μ • ψ := by simpa [sub_eq_zero] using h
      simp [h', smul_smul, inv_mul_cancel₀ hμ])
    (by
      ext ⟨ψ, h⟩
      have h' : adjoint T (T ψ) = μ • ψ := by simpa [sub_eq_zero] using h
      simp [h', smul_smul, inv_mul_cancel₀ hμ])

end GaugeField

#print axioms GaugeField.field_eq
#print axioms GaugeField.level_gauge
#print axioms GaugeField.index_gauge_field
#print axioms GaugeField.pair
