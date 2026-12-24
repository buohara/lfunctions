import Mathlib.Analysis.InnerProductSpace.Adjoint
import Mathlib.Analysis.InnerProductSpace.Projection.FiniteDimensional

/-!
# One operator, two sides

`d` is the coboundary, its adjoint is the boundary, and `D = d + adjoint d`.
`F = d ∘ d` is the field.  `V` is a real or complex inner product space of finite dimension.
-/

open LinearMap

namespace OneOperator

variable {𝕜 V : Type*} [RCLike 𝕜] [NormedAddCommGroup V] [InnerProductSpace 𝕜 V] [FiniteDimensional 𝕜 V]

local notation "⟪" x ", " y "⟫" => inner 𝕜 x y

/-- The derivative: coboundary plus boundary. -/
noncomputable def D (d : V →ₗ[𝕜] V) : V →ₗ[𝕜] V := d + adjoint d

/-- The identity with the field: the cross term of the two halves is `F = d ∘ d`. -/
theorem norm_sq_D (d : V →ₗ[𝕜] V) (ψ : V) :
    ‖D d ψ‖ ^ 2 = ‖d ψ‖ ^ 2 + ‖adjoint d ψ‖ ^ 2 + 2 * RCLike.re ⟪d (d ψ), ψ⟫ := by
  have h := norm_add_sq (𝕜 := 𝕜) (d ψ) (adjoint d ψ)
  rw [adjoint_inner_right] at h
  simp only [D, LinearMap.add_apply]
  linarith

/-- A solution has both halves zero exactly when the field term vanishes on it. -/
theorem halves_iff_field (d : V →ₗ[𝕜] V) {ψ : V} (h : D d ψ = 0) :
    (d ψ = 0 ∧ adjoint d ψ = 0) ↔ RCLike.re ⟪d (d ψ), ψ⟫ = 0 := by
  have e := norm_sq_D d ψ
  rw [h, norm_zero] at e
  constructor
  · rintro ⟨h1, -⟩; simp [h1]
  · intro h0
    rw [h0] at e
    have h1 : ‖d ψ‖ = 0 := by nlinarith [sq_nonneg ‖d ψ‖, sq_nonneg ‖adjoint d ψ‖]
    have h2 : ‖adjoint d ψ‖ = 0 := by nlinarith [sq_nonneg ‖d ψ‖, sq_nonneg ‖adjoint d ψ‖]
    exact ⟨norm_eq_zero.1 h1, norm_eq_zero.1 h2⟩

/-- Whatever the coboundary sends to zero, the field sends to zero. -/
theorem field_of_closed (d : V →ₗ[𝕜] V) {ψ : V} (h : d ψ = 0) : (d ∘ₗ d) ψ = 0 := by simp [h]

/-- If the field is injective, the coboundary has no nonzero closed element: the number side is empty. -/
theorem no_closed_of_field_injective (d : V →ₗ[𝕜] V) (hF : Function.Injective (d ∘ₗ d)) {ψ : V}
    (h : d ψ = 0) : ψ = 0 := hF (by simp [h])

/-- Without a field, `D ψ = 0` exactly when both halves vanish. -/
theorem D_eq_zero_iff (d : V →ₗ[𝕜] V) (hd : d ∘ₗ d = 0) (ψ : V) :
    D d ψ = 0 ↔ d ψ = 0 ∧ adjoint d ψ = 0 := by
  constructor
  · intro h
    refine (halves_iff_field d h).2 ?_
    have : d (d ψ) = 0 := LinearMap.congr_fun hd ψ
    simp [this]
  · rintro ⟨h1, h2⟩; simp [D, h1, h2]

/-- Existence: every closed element is a wave plus a coboundary. -/
theorem exists_wave (d : V →ₗ[𝕜] V) (hd : d ∘ₗ d = 0) {ψ : V} (h : d ψ = 0) :
    ∃ w φ, D d w = 0 ∧ ψ = w + d φ := by
  obtain ⟨y, hy, z, hz, e⟩ := (LinearMap.range d).exists_add_mem_mem_orthogonal ψ
  obtain ⟨φ, rfl⟩ := hy
  refine ⟨z, φ, (D_eq_zero_iff d hd z).2 ⟨?_, ?_⟩, by rw [e, add_comm]⟩
  · have hz' : z = ψ - d φ := by rw [e]; abel
    have : d (d φ) = 0 := LinearMap.congr_fun hd φ
    rw [hz', map_sub, h, this, sub_zero]
  · refine ext_inner_left 𝕜 fun v => ?_
    rw [adjoint_inner_right, inner_zero_right]
    exact (Submodule.mem_orthogonal _ _).1 hz _ ⟨v, rfl⟩

/-- Uniqueness: a wave that is a coboundary is zero. -/
theorem wave_unique (d : V →ₗ[𝕜] V) (hd : d ∘ₗ d = 0) {w φ : V} (h : D d w = 0) (e : w = d φ) : w = 0 := by
  have h2 := ((D_eq_zero_iff d hd w).1 h).2
  have : ⟪w, w⟫ = 0 := by
    nth_rewrite 1 [e]
    rw [← adjoint_inner_right, h2, inner_zero_right]
  exact inner_self_eq_zero.1 this

/-- The number side: closed elements up to coboundaries. -/
abbrev Classes (d : V →ₗ[𝕜] V) := ker d ⧸ (range d).comap (ker d).subtype

/-- Each wave gives its class. -/
noncomputable def toClass (d : V →ₗ[𝕜] V) (hd : d ∘ₗ d = 0) : ker (D d) →ₗ[𝕜] Classes d :=
  (Submodule.mkQ _).comp
    (Submodule.inclusion fun ψ h => mem_ker.2 ((D_eq_zero_iff d hd ψ).1 (mem_ker.1 h)).1)

/-- **The connection.**  Without a field, the waves of `D` and the algebraic classes are the same space. -/
theorem toClass_bijective (d : V →ₗ[𝕜] V) (hd : d ∘ₗ d = 0) : Function.Bijective (toClass d hd) := by
  constructor
  · rw [← LinearMap.ker_eq_bot, LinearMap.ker_eq_bot']
    rintro ⟨w, hw⟩ h
    have h' := (Submodule.Quotient.mk_eq_zero _).1 h
    obtain ⟨φ, hφ⟩ := h'
    exact Subtype.ext (wave_unique d hd (mem_ker.1 hw) hφ.symm)
  · intro c
    obtain ⟨⟨ψ, hψ⟩, rfl⟩ := Submodule.Quotient.mk_surjective _ c
    obtain ⟨w, φ, hw, e⟩ := exists_wave d hd (mem_ker.1 hψ)
    refine ⟨⟨w, mem_ker.2 hw⟩, ?_⟩
    refine (Submodule.Quotient.eq _).2 ?_
    refine ⟨-φ, ?_⟩
    simp [e]

noncomputable def wavesEquivClasses (d : V →ₗ[𝕜] V) (hd : d ∘ₗ d = 0) : ker (D d) ≃ₗ[𝕜] Classes d :=
  LinearEquiv.ofBijective (toClass d hd) (toClass_bijective d hd)

/-- Any map that commutes with the coboundary (Frobenius does) acts on the classes. No length is used. -/
noncomputable def onClasses (d U : V →ₗ[𝕜] V) (hU : d ∘ₗ U = U ∘ₗ d) : Classes d →ₗ[𝕜] Classes d :=
  Submodule.mapQ _ _
    (U.restrict (p := ker d) (q := ker d) fun ψ h => by
      have : d (U ψ) = U (d ψ) := LinearMap.congr_fun hU ψ
      rw [mem_ker] at h ⊢; rw [this, h, map_zero])
    (by
      rintro ⟨ψ, _⟩ ⟨φ, hφ⟩
      have : d (U φ) = U (d φ) := LinearMap.congr_fun hU φ
      exact ⟨U φ, by simpa [this] using congrArg U hφ⟩)

/-- Hence it acts on the waves, through the connection. -/
noncomputable def onWaves (d U : V →ₗ[𝕜] V) (hd : d ∘ₗ d = 0) (hU : d ∘ₗ U = U ∘ₗ d) :
    ker (D d) →ₗ[𝕜] ker (D d) :=
  (wavesEquivClasses d hd).symm.toLinearMap ∘ₗ onClasses d U hU ∘ₗ (wavesEquivClasses d hd).toLinearMap

end OneOperator

#print axioms OneOperator.norm_sq_D
#print axioms OneOperator.halves_iff_field
#print axioms OneOperator.toClass_bijective
#print axioms OneOperator.onWaves
