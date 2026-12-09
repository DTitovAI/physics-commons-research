import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.GCongr
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite count and risk inequalities used in the written proof of PC-1422. -/
namespace BinarySorter

private theorem rootPolynomial {s t : ℝ} (hs : 0 ≤ s) (ht : 0 ≤ t) :
    60 * (t^2)^3 * (s-t)^2 ≤
      24 * (t^2)^2 * (s^2-t^2)^2 + 40 * (s^2-t^2)^4 := by
  have young : 15 * ((s^2-t^2)-(s-t)^2)^2 ≤
      24 * (s^2-t^2)^2 + 40 * (s-t)^4 := by
    nlinarith only [sq_nonneg (3*(s^2-t^2)+5*(s-t)^2)]
  have ht4 : t^4 ≤ (s+t)^4 := by
    gcongr
    linarith
  have h4 : t^4*(s-t)^4 ≤ (s^2-t^2)^4 := by
    calc
      _ ≤ (s+t)^4*(s-t)^4 := mul_le_mul_of_nonneg_right ht4 (by positivity)
      _ = _ := by ring
  have hy := mul_le_mul_of_nonneg_right young (show 0 ≤ t^4 by positivity)
  nlinarith only [hy, h4]

/-- A nonnegative count law with the two stated central moment bounds suffices. -/
theorem rootCountRisk {n : ℕ} (w k : Fin n → ℝ) (μ : ℝ) (hμ : 9 ≤ μ)
    (hw : ∀ i, 0 ≤ w i) (hk : ∀ i, 0 ≤ k i)
    (h2 : ∑ i, w i * (k i-μ)^2 ≤ μ)
    (h4 : ∑ i, w i * (k i-μ)^4 ≤ 3*μ^2+μ) :
    ∑ i, w i * (Real.sqrt (k i)-Real.sqrt μ)^2 ≤ 16/25 := by
  have hpos : 0 < μ := by linarith
  have per (i : Fin n) :
      60 * μ^3 * (Real.sqrt (k i)-Real.sqrt μ)^2 ≤
        24 * μ^2 * (k i-μ)^2 + 40 * (k i-μ)^4 := by
    have h := rootPolynomial (Real.sqrt_nonneg (k i)) (Real.sqrt_nonneg μ)
    rwa [Real.sq_sqrt (hk i), Real.sq_sqrt hpos.le] at h
  have total :
      60*μ^3 * (∑ i, w i*(Real.sqrt (k i)-Real.sqrt μ)^2) ≤
        24*μ^2*(∑ i, w i*(k i-μ)^2) + 40*(∑ i, w i*(k i-μ)^4) := by
    simp only [Finset.mul_sum, ← Finset.sum_add_distrib]
    apply Finset.sum_le_sum
    intro i _
    simpa only [mul_add, mul_left_comm, mul_assoc, mul_comm] using
      mul_le_mul_of_nonneg_left (per i) (hw i)
  have bounded := add_le_add (mul_le_mul_of_nonneg_left h2 (show 0 ≤ 24*μ^2 by positivity))
    (mul_le_mul_of_nonneg_left h4 (by norm_num : (0:ℝ) ≤ 40))
  have poly : 24*μ^2*μ+40*(3*μ^2+μ) ≤ 60*μ^3*(16/25) := by
    have a := mul_nonneg (sub_nonneg.mpr hμ) (show 0 ≤ μ by linarith)
    have b := mul_nonneg (sub_nonneg.mpr hμ) (sq_nonneg μ)
    nlinarith only [a,b,hpos.le]
  exact (le_of_mul_le_mul_left (total.trans (bounded.trans poly)) (by positivity : 0 < 60*μ^3))

/-- A pair of endpoint densities suffices even for a biased estimator. -/
theorem endpointLoss (a b z : ℝ) : (b-a)^2/2 ≤ (z-a)^2+(z-b)^2 := by
  nlinarith only [sq_nonneg (2*z-a-b)]

theorem riskThresholds :
    let d₀ : ℝ := 1/50
    let d₁ : ℝ := 2/25
    let δ : ℝ := 1/500
    let m : ℝ := 250000
    let n : ℝ := 750000
    let v := 1+d₁^2/4
    let q := 4/(m+n)
    let h := d₁^3/32
    let noise := 16*(16/25)/(n/2)
    let fourth := 3*v^2/m^2 + 6*δ^2*v/m + δ^4
    (9 < (n/2)*(d₀^2/16)*(1-d₀^2/32)) ∧
    (noise < (523/100000:ℝ)^2) ∧
    (noise+h^2+4*fourth/d₀^2+2*h*(523/100000) < 292/10000000) ∧
    (292/10000000 < 10*q) ∧
    (2+6*(d₁/2)^2+(d₁/2)^4 < (71/50:ℝ)^2) ∧
    (25*q < 420/1000000) ∧
    (420/1000000 < (d₁-d₀)^2*(1-1000/16*(d₁^2-d₀^2)*(71/50))/4) := by
  norm_num

end BinarySorter
