import Mathlib.NumberTheory.Zsqrtd.GaussianInt
import Mathlib.NumberTheory.SumTwoSquares
import Mathlib.Order.Interval.Finset.Defs
import Mathlib.Data.Int.Interval
import Mathlib.Tactic

/-!
# The number side for the square: `Z[i]`

`S n` is the set of whole numbers `a + b i` of norm `a² + b² = n`, and `A n` is the sum of `z⁴` over it.
-/

namespace Gaussian

local notation "ℤi" => GaussianInt

/-- The numbers of norm `n`. -/
def S (n : ℕ) : Finset ℤi :=
  ((Finset.Icc (-(n : ℤ)) n ×ˢ Finset.Icc (-(n : ℤ)) n).filter fun x : ℤ × ℤ => x.1 * x.1 + x.2 * x.2 = (n : ℤ)).image
    fun x => ⟨x.1, x.2⟩

lemma norm_eq (z : ℤi) : z.norm = z.re * z.re + z.im * z.im := by rw [Zsqrtd.norm]; ring

lemma mem_S {n : ℕ} {z : ℤi} : z ∈ S n ↔ z.norm = n := by
  simp only [S, Finset.mem_image, Finset.mem_filter, Finset.mem_product, Finset.mem_Icc, norm_eq]
  constructor
  · rintro ⟨x, ⟨-, h⟩, rfl⟩; exact h
  · intro h
    refine ⟨(z.re, z.im), ⟨⟨⟨?_, ?_⟩, ⟨?_, ?_⟩⟩, h⟩, rfl⟩ <;>
      nlinarith [mul_self_nonneg z.re, mul_self_nonneg z.im, mul_self_nonneg (z.re - 1), mul_self_nonneg (z.re + 1),
        mul_self_nonneg (z.im - 1), mul_self_nonneg (z.im + 1), Int.le_self_sq z.re, Int.le_self_sq z.im,
        Int.le_self_sq (-z.re), Int.le_self_sq (-z.im)]

/-- The sum of `z⁴` over the numbers of norm `n`. -/
def A (n : ℕ) : ℤi := ∑ z ∈ S n, z ^ 4

/-- The hand case: `56 = (-4)(-14)`, times the four units. -/
example : A 2 = 4 * (-4) ∧ A 5 = 4 * (-14) ∧ A 10 = 4 * 56 := by decide +kernel

lemma card_units : (S 1).card = 4 := by decide +kernel

lemma units_eq {u : ℤi} (h : u ∈ S 1) : u = 1 ∨ u = -1 ∨ u = ⟨0, 1⟩ ∨ u = ⟨0, -1⟩ := by
  revert u; decide +kernel

lemma ne_zero {n : ℕ} (hn : n ≠ 0) {z : ℤi} (h : z ∈ S n) : z ≠ 0 := by
  rintro rfl; rw [mem_S, Zsqrtd.norm_zero] at h; exact hn (by exact_mod_cast h.symm)

/-- A number divides its norm. -/
lemma dvd_norm {n : ℕ} {z : ℤi} (h : z ∈ S n) : z ∣ (n : ℤi) := by
  refine ⟨star z, ?_⟩
  rw [← Zsqrtd.norm_eq_mul_conj, mem_S.1 h]; norm_cast

/-- Numbers of coprime norms are coprime. -/
lemma coprime {m n : ℕ} (hmn : m.Coprime n) {x y : ℤi} (hx : x ∈ S m) (hy : y ∈ S n) : IsCoprime x y := by
  have h : IsCoprime ((m : ℤ) : ℤi) ((n : ℤ) : ℤi) := (Nat.isCoprime_iff_coprime.2 hmn).map (Int.castRingHom ℤi)
  push_cast at h
  exact (h.of_isCoprime_of_dvd_left (dvd_norm hx)).of_isCoprime_of_dvd_right (dvd_norm hy)

/-- **Factorisation**: a number of norm `m n`, with `m` and `n` coprime, is a product of norms `m` and `n`. -/
lemma exists_factor {m n : ℕ} (hmn : m.Coprime n) {z : ℤi} (h : z ∈ S (m * n)) :
    ∃ x ∈ S m, ∃ y ∈ S n, x * y = z := by
  have hz := dvd_norm h
  push_cast at hz
  obtain ⟨x, y, hx, hy, rfl⟩ := exists_dvd_and_dvd_of_dvd_mul hz
  have hN : x.norm.natAbs * y.norm.natAbs = m * n := by
    have := mem_S.1 h
    rw [Zsqrtd.norm_mul] at this
    rw [← Int.natAbs_mul, this]; exact Int.natAbs_natCast _
  have dv : ∀ {w : ℤi} {k : ℕ}, w ∣ (k : ℤi) → w.norm.natAbs ∣ k * k := by
    rintro w k ⟨v, hv⟩
    have := congrArg (fun a : ℤi => a.norm.natAbs) hv
    simp only [Zsqrtd.norm_mul, Int.natAbs_mul, Zsqrtd.norm_natCast, Int.natAbs_natCast] at this
    exact ⟨_, this⟩
  have h1 : x.norm.natAbs ∣ m := by
    have c : x.norm.natAbs.Coprime n := Nat.Coprime.coprime_dvd_left (dv hx) (Nat.Coprime.mul_left hmn hmn)
    exact c.dvd_of_dvd_mul_right (hN ▸ dvd_mul_right _ _)
  have h2 : y.norm.natAbs ∣ n := by
    have c : y.norm.natAbs.Coprime m := Nat.Coprime.coprime_dvd_left (dv hy) (Nat.Coprime.mul_left hmn.symm hmn.symm)
    exact c.dvd_of_dvd_mul_left (hN ▸ dvd_mul_left _ _)
  have key : x.norm.natAbs = m ∧ y.norm.natAbs = n := by
    obtain ⟨a, ha⟩ := h1
    obtain ⟨b, hb⟩ := h2
    rcases Nat.eq_zero_or_pos (x.norm.natAbs * y.norm.natAbs) with h0 | h0
    · have h0' : m * n = 0 := by rw [← hN]; exact h0
      rcases Nat.mul_eq_zero.1 h0' with rfl | rfl
      · have hn : n = 1 := by simpa using hmn
        subst hn
        have hy1 : y.norm.natAbs = 1 := Nat.dvd_one.1 ⟨b, hb⟩
        rw [hy1] at h0; exact ⟨by simpa using h0, hy1⟩
      · have hm : m = 1 := by simpa using hmn
        subst hm
        have hx1 : x.norm.natAbs = 1 := Nat.dvd_one.1 ⟨a, ha⟩
        rw [hx1] at h0; exact ⟨hx1, by simpa using h0⟩
    · have hab : a * b = 1 := by
        have : x.norm.natAbs * y.norm.natAbs * (a * b) = x.norm.natAbs * y.norm.natAbs * 1 := by
          calc _ = (x.norm.natAbs * a) * (y.norm.natAbs * b) := by ring
            _ = m * n := by rw [← ha, ← hb]
            _ = _ := by rw [hN, mul_one]
        exact Nat.eq_of_mul_eq_mul_left h0 this
      obtain ⟨rfl, rfl⟩ := mul_eq_one.1 hab
      exact ⟨by rw [mul_one] at ha; exact ha.symm, by rw [mul_one] at hb; exact hb.symm⟩
  refine ⟨x, mem_S.2 ?_, y, mem_S.2 ?_, rfl⟩
  · rw [← key.1, Int.natAbs_of_nonneg (GaussianInt.norm_nonneg x)]
  · rw [← key.2, Int.natAbs_of_nonneg (GaussianInt.norm_nonneg y)]

/-- The factorisation is unique up to the four units. -/
lemma card_fiber {m n : ℕ} (hm : m ≠ 0) (hmn : m.Coprime n) {z : ℤi} (h : z ∈ S (m * n)) :
    ((S m ×ˢ S n).filter fun p => p.1 * p.2 = z).card = 4 := by
  obtain ⟨x, hx, y, hy, rfl⟩ := exists_factor hmn h
  rw [← card_units]; symm
  refine Finset.card_bij (fun u _ => (u * x, star u * y)) ?_ ?_ ?_
  · intro u hu
    have hu1 : u * star u = 1 := by rw [← Zsqrtd.norm_eq_mul_conj, mem_S.1 hu]; norm_cast
    simp only [Finset.mem_filter, Finset.mem_product]
    refine ⟨⟨mem_S.2 ?_, mem_S.2 ?_⟩, ?_⟩
    · rw [Zsqrtd.norm_mul, mem_S.1 hu, mem_S.1 hx]; simp
    · rw [Zsqrtd.norm_mul, Zsqrtd.norm_conj, mem_S.1 hu, mem_S.1 hy]; simp
    · linear_combination (x * y) * hu1
  · intro u _ v _ huv
    exact mul_right_cancel₀ (ne_zero hm hx) (Prod.ext_iff.1 huv).1
  · rintro ⟨x', y'⟩ hp
    simp only [Finset.mem_filter, Finset.mem_product] at hp
    obtain ⟨⟨hx', hy'⟩, e⟩ := hp
    have d : x ∣ x' := (coprime hmn hx hy').dvd_of_dvd_mul_right ⟨y, e⟩
    obtain ⟨u, rfl⟩ := d
    have hx0 := ne_zero hm hx
    have hu : u ∈ S 1 := by
      have h1 := mem_S.1 hx'
      rw [Zsqrtd.norm_mul, mem_S.1 hx] at h1
      refine mem_S.2 (mul_left_cancel₀ (a := (m : ℤ)) (by exact_mod_cast hm) ?_)
      rw [h1]; simp
    have hu1 : u * star u = 1 := by rw [← Zsqrtd.norm_eq_mul_conj, mem_S.1 hu]; norm_cast
    refine ⟨u, hu, Prod.ext (mul_comm _ _) ?_⟩
    have e' : u * y' = y := mul_left_cancel₀ hx0 (by linear_combination e)
    change star u * y = y'
    rw [← e']; linear_combination y' * hu1

/-- **The coefficients multiply** over coprime norms: with `a n = A n / 4`, `a (m n) = a m * a n`. -/
theorem A_mul {m n : ℕ} (hm : m ≠ 0) (hmn : m.Coprime n) : A m * A n = 4 * A (m * n) := by
  have h1 : A m * A n = ∑ p ∈ S m ×ˢ S n, (p.1 * p.2) ^ 4 := by
    rw [A, A, Finset.sum_mul_sum, ← Finset.sum_product']
    exact Finset.sum_congr rfl fun p _ => by ring
  have hmap : ∀ p ∈ S m ×ˢ S n, p.1 * p.2 ∈ S (m * n) := by
    intro p hp
    obtain ⟨a, b⟩ := Finset.mem_product.1 hp
    rw [mem_S, Zsqrtd.norm_mul, mem_S.1 a, mem_S.1 b]; push_cast; ring
  rw [h1, ← Finset.sum_fiberwise_of_maps_to hmap, A, Finset.mul_sum]
  refine Finset.sum_congr rfl fun z hz => ?_
  rw [Finset.sum_congr rfl (g := fun _ => z ^ 4) fun p hp => by rw [(Finset.mem_filter.1 hp).2],
    Finset.sum_const, card_fiber hm hmn hz, nsmul_eq_mul]
  norm_num

/-- **Frobenius** `x ↦ x^p` keeps `i` when `p = 1` modulo 4 and swaps it with `-i` when `p = 3`. -/
theorem frobenius_I (p : ℕ) :
    (p % 4 = 1 → (⟨0, 1⟩ : ℤi) ^ p = ⟨0, 1⟩) ∧ (p % 4 = 3 → (⟨0, 1⟩ : ℤi) ^ p = ⟨0, -1⟩) := by
  have h4 : (⟨0, 1⟩ : ℤi) ^ 4 = 1 := by decide +kernel
  constructor <;> intro h <;> rw [← Nat.div_add_mod p 4, h, pow_add, pow_mul, h4, one_pow, one_mul] <;> decide +kernel

/-- Where Frobenius swaps, no number has norm `p`, and the coefficient is 0. -/
theorem A_swap {p : ℕ} (h : p % 4 = 3) : A p = 0 := by
  have : S p = ∅ := by
    refine Finset.eq_empty_of_forall_notMem fun z hz => ?_
    rw [mem_S, norm_eq] at hz
    have h1 : z.re * z.re % 4 = 0 ∨ z.re * z.re % 4 = 1 := by
      rcases Int.emod_two_eq_zero_or_one z.re with h | h <;> [left; right] <;> obtain ⟨k, hk⟩ : ∃ k, z.re = 2 * k + z.re % 2 := ⟨z.re / 2, by omega⟩ <;> rw [hk, h] <;> ring_nf <;> omega
    have h2 : z.im * z.im % 4 = 0 ∨ z.im * z.im % 4 = 1 := by
      rcases Int.emod_two_eq_zero_or_one z.im with h | h <;> [left; right] <;> obtain ⟨k, hk⟩ : ∃ k, z.im = 2 * k + z.im % 2 := ⟨z.im / 2, by omega⟩ <;> rw [hk, h] <;> ring_nf <;> omega
    omega
  rw [A, this, Finset.sum_empty]

/-- Where Frobenius keeps `i`, `p = π π̄`, and the coefficient is `π⁴ + π̄⁴`, times the four units. -/
theorem A_keep {p : ℕ} [hp : Fact p.Prime] (h : p % 4 = 1) :
    ∃ π : ℤi, π * star π = p ∧ A p = 4 * (π ^ 4 + star π ^ 4) := by
  obtain ⟨a, b, hab⟩ := Nat.Prime.sq_add_sq (p := p) (by omega)
  let π : ℤi := ⟨a, b⟩
  have hπ : π ∈ S p := by rw [mem_S, norm_eq]; simp only [π]; rw [← hab]; push_cast; ring
  have hπ' : star π ∈ S p := by rw [mem_S, Zsqrtd.norm_conj]; exact mem_S.1 hπ
  have hm : π * star π = p := by rw [← Zsqrtd.norm_eq_mul_conj, mem_S.1 hπ]; norm_cast
  have hp0 : p ≠ 0 := hp.out.ne_zero
  have irr : ∀ {z : ℤi}, z ∈ S p → Prime z := by
    intro z hz
    refine Irreducible.prime ⟨fun hu => ?_, fun x y e => ?_⟩
    · have := Zsqrtd.norm_eq_one_iff.2 hu
      rw [mem_S.1 hz] at this; exact hp.out.one_lt.ne' (by simpa using this)
    · have h1 := mem_S.1 hz
      rw [e, Zsqrtd.norm_mul] at h1
      have h2 : x.norm.natAbs * y.norm.natAbs = p := by rw [← Int.natAbs_mul, h1]; simp
      rcases (Nat.dvd_prime hp.out).1 ⟨_, h2.symm⟩ with h3 | h3
      · exact Or.inl (Zsqrtd.norm_eq_one_iff.1 h3)
      · refine Or.inr (Zsqrtd.norm_eq_one_iff.1 ?_)
        rw [h3] at h2; exact Nat.eq_of_mul_eq_mul_left hp.out.pos (by rw [h2, mul_one])
  have assoc : ∀ {z w : ℤi}, z ∈ S p → w ∈ S p → z ∣ w → ∃ u ∈ S 1, w = u * z := by
    rintro z w hz hw ⟨u, rfl⟩
    refine ⟨u, mem_S.2 (mul_left_cancel₀ (a := (p : ℤ)) (by exact_mod_cast hp0) ?_), mul_comm _ _⟩
    have := mem_S.1 hw
    rw [Zsqrtd.norm_mul, mem_S.1 hz] at this
    rw [this]; simp
  have hS : S p = (S 1).image (· * π) ∪ (S 1).image (· * star π) := by
    ext z
    simp only [Finset.mem_union, Finset.mem_image]
    constructor
    · intro hz
      have hd : z ∣ π * star π := hm ▸ dvd_norm hz
      rcases (irr hz).dvd_or_dvd hd with h | h
      · obtain ⟨u, hu, e⟩ := assoc hz hπ h
        have hu1 : star u * u = 1 := by rw [mul_comm, ← Zsqrtd.norm_eq_mul_conj, mem_S.1 hu]; norm_cast
        exact Or.inl ⟨star u, by rw [mem_S, Zsqrtd.norm_conj]; exact mem_S.1 hu, by rw [e]; linear_combination z * hu1⟩
      · obtain ⟨u, hu, e⟩ := assoc hz hπ' h
        have hu1 : star u * u = 1 := by rw [mul_comm, ← Zsqrtd.norm_eq_mul_conj, mem_S.1 hu]; norm_cast
        exact Or.inr ⟨star u, by rw [mem_S, Zsqrtd.norm_conj]; exact mem_S.1 hu, by rw [e]; linear_combination z * hu1⟩
    · rintro (⟨u, hu, rfl⟩ | ⟨u, hu, rfl⟩)
      · rw [mem_S, Zsqrtd.norm_mul, mem_S.1 hu, mem_S.1 hπ]; simp
      · rw [mem_S, Zsqrtd.norm_mul, mem_S.1 hu, mem_S.1 hπ']; simp
  have hodd : a * a + b * b = p := by rw [← hab]; ring
  have hab' : a ≠ b := by rintro rfl; omega
  have ha0 : a ≠ 0 := by
    rintro rfl
    exact hp.out.not_isSquare ⟨b, by rw [← hodd]; ring⟩
  have hb0 : b ≠ 0 := by
    rintro rfl
    exact hp.out.not_isSquare ⟨a, by rw [← hodd]; ring⟩
  have hdis : Disjoint ((S 1).image (· * π)) ((S 1).image (· * star π)) := by
    rw [Finset.disjoint_left]
    intro z h1 h2
    obtain ⟨u, hu, rfl⟩ := Finset.mem_image.1 h1
    obtain ⟨v, hv, e⟩ := Finset.mem_image.1 h2
    have hu1 : star u * u = 1 := by rw [mul_comm, ← Zsqrtd.norm_eq_mul_conj, mem_S.1 hu]; norm_cast
    have e' : (star u * v) * star π = π := by linear_combination (star u) * e + π * hu1
    have hw : star u * v ∈ S 1 := by
      rw [mem_S, Zsqrtd.norm_mul, Zsqrtd.norm_conj, mem_S.1 hu, mem_S.1 hv]; norm_num
    rcases units_eq hw with h | h | h | h <;> rw [h] at e' <;>
      simp only [π, Zsqrtd.ext_iff, Zsqrtd.re_mul, Zsqrtd.im_mul, Zsqrtd.re_star, Zsqrtd.im_star, Zsqrtd.re_one,
        Zsqrtd.im_one, Zsqrtd.re_neg, Zsqrtd.im_neg] at e' <;> omega
  have u4 : ∀ u ∈ S 1, u ^ 4 = 1 := by decide +kernel
  refine ⟨π, hm, ?_⟩
  have sm : ∀ w : ℤi, w ∈ S p → ∑ z ∈ (S 1).image (· * w), z ^ 4 = 4 * w ^ 4 := by
    intro w hw
    rw [Finset.sum_image fun x _ y _ e => mul_right_cancel₀ (ne_zero hp0 hw) e,
      Finset.sum_congr rfl (g := fun _ => w ^ 4) fun u hu => by rw [mul_pow, u4 u hu, one_mul],
      Finset.sum_const, card_units, nsmul_eq_mul]
    norm_num
  rw [A, hS, Finset.sum_union hdis, sm π hπ, sm _ hπ']; ring

end Gaussian

