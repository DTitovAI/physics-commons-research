import Mathlib.Analysis.Convex.SpecificFunctions.Basic
import Mathlib.Analysis.Convex.Jensen
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Quantitative lemmas for PC-7057. The full spectral and ontological arguments
are in the written proof. All theorems use only standard Lean/Mathlib axioms. -/
namespace OnticDecoding

/-- Equation (3) implies the claimed bound for every posterior. -/
theorem posterior_mistakes_lt (s m : ℝ) (hs : 0 < s)
    (spectral : ∀ u : ℝ, 0 < u → u ≤ s →
      (1 - u ^ 2) ^ (m / 2) * (1 + u * m) < 2) :
    m < max 6 (2 / s) := by
  by_contra! h
  have hm6 : 6 ≤ m := (le_max_left _ _).trans h
  have hm : 0 < m := by linarith
  have hsm : 2 / s ≤ m := (le_max_right _ _).trans h
  have hus : 2 / m ≤ s := (div_le_iff₀ hm).2 (by
    simpa [mul_comm] using (div_le_iff₀ hs).1 hsm)
  have hu : 0 < 2 / m := div_pos (by norm_num) hm
  have hsmall : 2 / m ≤ 1/3 := (div_le_iff₀ hm).2 (by linarith)
  have hz : -1 ≤ -((2 / m)^2) := by nlinarith [sq_nonneg (2 / m - 1/3)]
  have hb := one_add_mul_self_le_rpow_one_add hz (show (1 : ℝ) ≤ m / 2 by linarith)
  have hcoef : m / 2 * -((2/m)^2) = -(2/m) := by
    field_simp
  rw [hcoef] at hb
  have hb' : 1 - 2/m ≤ (1 - (2/m)^2) ^ (m / 2) := by
    simpa only [sub_eq_add_neg] using hb
  have hmul : (2/m)*m = 2 := div_mul_cancel₀ _ hm.ne'
  have hbad := spectral (2/m) hu hus
  rw [hmul] at hbad
  linarith

/-- Conditional first moment used in the Jensen step, for finite binary labels.
Only the single-site mean and off-diagonal pair moments are needed. -/
theorem pairwise_mistake_moment {ι Ω : Type*} [Fintype ι] [DecidableEq ι] [Fintype Ω]
    (q : Ω → ℝ) (d : ι → Ω → ℝ) (p : ι → ℝ) (i : ι)
    (hmean : ∑ x, q x * d i x = p i)
    (hidem : ∀ x, d i x * d i x = d i x)
    (hpair : ∀ j, j ≠ i → ∑ x, q x * d i x * d j x = p i * p j) :
    ∑ x, q x * d i x * ((∑ j, d j x) - 1) = p i * ((∑ j, p j) - p i) := by
  classical
  have hid : ∑ x, q x * d i x * d i x = p i := by
    simpa only [mul_assoc, hidem] using hmean
  have hdiag : (∑ j, ∑ x, q x * d i x * d j x) =
      (∑ j ∈ Finset.univ.erase i, p i * p j) + p i := by
    rw [← Finset.sum_erase_add _ _ (Finset.mem_univ i)]
    congr 1
    · exact Finset.sum_congr rfl (fun j hj => hpair j (Finset.ne_of_mem_erase hj))
  simp_rw [mul_sub, mul_one, Finset.mul_sum] at *
  rw [Finset.sum_sub_distrib, Finset.sum_comm, hdiag, hmean]
  rw [← Finset.sum_erase_add _ (fun j => p i * p j) (Finset.mem_univ i)]
  ring

/-- Unnormalized conditional Jensen step for one excited output direction. -/
theorem exponential_moment {Ω : Type*} [Fintype Ω] (q h : Ω → ℝ) (b p a : ℝ)
    (hb : 0 < b) (hp : 0 < p) (hq : ∀ x, 0 ≤ q x)
    (mass : ∑ x, q x = p) (moment : ∑ x, q x * h x = p * a) :
    p * b ^ a ≤ ∑ x, q x * b ^ h x := by
  have norm : ∑ x, p⁻¹ * q x = 1 := by rw [← Finset.mul_sum, mass, inv_mul_cancel₀ hp.ne']
  have scaled (v : Ω → ℝ) :
      (∑ x, p⁻¹ * q x * v x) = p⁻¹ * ∑ x, q x * v x := by
    simp_rw [mul_assoc, ← Finset.mul_sum]
  have j := (convexOn_rpow_left hb).map_sum_le
    (fun x (_ : x ∈ Finset.univ) => mul_nonneg (inv_nonneg.mpr hp.le) (hq x))
    norm (fun x (_ : x ∈ Finset.univ) => Set.mem_univ (h x))
  simp only [smul_eq_mul, scaled, moment, inv_mul_cancel_left₀ hp.ne'] at j
  have result := mul_le_mul_of_nonneg_left j hp.le
  simpa only [mul_inv_cancel_left₀ hp.ne'] using result

/-- The erasure branch leaves a valid residual probability distribution. -/
theorem erasure_residual {O : Type*} [Fintype O] (v a : O → ℝ) (w : ℝ)
    (hw : w < 1) (hv : ∑ o, v o = 1) (ha : ∑ o, a o = 1)
    (dom : ∀ o, w * a o ≤ v o) :
    (∀ o, 0 ≤ (v o - w * a o) / (1 - w)) ∧
    (∑ o, (v o - w * a o) / (1 - w)) = 1 ∧
    (∀ o, w * a o + (1 - w) * ((v o - w * a o) / (1 - w)) = v o) := by
  have hpos : 0 < 1 - w := by linarith
  refine ⟨fun o => div_nonneg (sub_nonneg.mpr (dom o)) hpos.le, ?_, ?_⟩
  · simp_rw [div_eq_mul_inv]
    rw [← Finset.sum_mul, Finset.sum_sub_distrib, ← Finset.mul_sum, hv, ha, mul_one,
      mul_inv_cancel₀ hpos.ne']
  · intro o
    field_simp
    ring

#print axioms posterior_mistakes_lt
#print axioms pairwise_mistake_moment
#print axioms exponential_moment
#print axioms erasure_residual
end OnticDecoding
