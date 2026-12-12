import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination

/- Auxiliary finite and scalar checks. No formalization of the PDE estimates. -/
namespace PeriodicClosure
open Finset

/-- Tensor interpolation is used through the stated identity h.
    Splitting the signed correction and normalizing preserves each matched test. -/
theorem match_test {ι : Type} (s : Finset ι) (x y g m : ℝ)
    (p n z : ι → ℝ)
    (h : x - y = ∑ i ∈ s, (p i - n i) * z i) :
    (x + g + ∑ i ∈ s, n i * z i) / (2+m)
    = (y + g + ∑ i ∈ s, p i * z i) / (2+m) := by
  simp only [sub_mul, sum_sub_distrib] at h
  congr 1
  linarith

/-- The two-atom covariance against a pair of scalar observations. -/
theorem covariance (x y a b : ℝ) :
    (x*y+a*b)/2 - ((x+a)/2)*((y+b)/2) = (x-a)*(y-b)/4 := by ring

/-- Relative energy difference after projection. -/
theorem energy_margin (x y e : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y)
    (hr : x ≤ 5/4) (he : |x-y| ≤ e) :
    |x^2/2-y^2/2| ≤ (5/4+e/2)*e := by
  have hy' : y ≤ 5/4+e := by linarith [(abs_le.mp he).1]
  have he' : 0 ≤ e := le_trans (abs_nonneg _) he
  have h1 : |x+y| ≤ 5/2+e := by rw [abs_of_nonneg (add_nonneg hx hy)]; linarith
  rw [show x^2/2-y^2/2 = (x+y)*(x-y)/2 by ring, abs_div, abs_mul,
      abs_of_pos (by norm_num : (0:ℝ)<2)]
  nlinarith only [mul_le_mul h1 he (abs_nonneg _) (by linarith : (0:ℝ) ≤ 5/2+e)]

/-- Certified margins from the printed upper bound on the L2 error. -/
theorem force_interval (exact approx e : ℝ)
    (he : 0 ≤ e) (he' : e ≤ 2826/1000000000)
    (lo : 7215147173/10000000000 < approx) (hi : approx < 7215147174/10000000000)
    (hd : |exact-approx| ≤ 7/4*(5/2+e)*e) :
    721502/1000000 < exact ∧ exact < 721528/1000000 := by
  have hh := mul_le_mul_of_nonneg_right he' he
  obtain ⟨hl,hu⟩ := abs_le.mp hd
  constructor <;> nlinarith only [hl, hu, hh, he', lo, hi]

theorem net_fraction (tr approx loss e : ℝ)
    (he : 0 ≤ e) (he' : e ≤ 2826/1000000000)
    (hl : 0 ≤ loss) (hl' : loss ≤ 3/8000000)
    (lo : 2292841385/100000000000 < approx)
    (hi : approx < 2292841387/100000000000)
    (h : |tr+loss-approx| ≤ (5/4+e/2)*e) :
    305660/10000000 < 4*tr/3 ∧ 4*tr/3 < 305760/10000000 := by
  have hh := mul_le_mul_of_nonneg_right he' he
  obtain ⟨ha,hb⟩ := abs_le.mp h
  constructor <;> nlinarith only [ha, hb, hh, he', lo, hi, hl, hl']

/-- Geometric step for the norm of a real symmetric trilinear form. -/
theorem improve_pair (c d : ℝ) (hc : 0 ≤ c) (hlt : c < 1)
    (hd : 0 ≤ d) (hs : d^2 = (1+c)/2) : c < d := by
  nlinarith [mul_pos (sub_pos.mpr hlt) (by linarith : (0:ℝ) < 2*c+1)]

/-- Small ball estimate for the coupled transfer. -/
theorem contraction_ball (C ε s b : ℝ) (hc : 0 < C) (hs : 0 ≤ s)
    (h : s ≤ ε) (hsmall : 8*C*ε < 1) (hb : 2*C*b ≤ ε) :
    C*(b+(ε+s)^2) ≤ ε ∧ C*(ε+s) < 1 := by
  have hε : 0 ≤ ε := le_trans hs h
  have hp : (ε+s)^2 ≤ 4*ε^2 := by
    nlinarith [mul_nonneg (sub_nonneg.mpr h) (by linarith : (0:ℝ) ≤ 3*ε+s)]
  constructor
  · nlinarith only [mul_le_mul_of_nonneg_left hp hc.le,
      mul_le_mul_of_nonneg_right hsmall.le hε, hb]
  · nlinarith [mul_le_mul_of_nonneg_left h hc.le]
end PeriodicClosure

#print axioms PeriodicClosure.match_test
#print axioms PeriodicClosure.covariance
#print axioms PeriodicClosure.energy_margin
#print axioms PeriodicClosure.force_interval
#print axioms PeriodicClosure.net_fraction
#print axioms PeriodicClosure.improve_pair
#print axioms PeriodicClosure.contraction_ball
