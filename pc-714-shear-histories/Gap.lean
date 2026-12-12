import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination

/-!
Selected scalar steps in the observation and minimax bounds.
No claim of a formalization of the stochastic representation or the PDE.
-/
namespace HistoryGap

theorem hidden_frequency (T k r : ℝ)
    (hT : 1 < T) (hk : 1 ≤ |k|) (hr : |r| ≤ 2) :
    2*(T-1) ≤ |2*T*k+r| := by
  have h : 2*T ≤ |2*T*k| := by
    rw [abs_mul, abs_of_nonneg (by linarith : 0 ≤ 2*T)]
    nlinarith
  have e := abs_add_le (2*T*k+r) (-r)
  rw [add_neg_cancel_right, abs_neg] at e
  linarith

theorem independent_weighting (m p q D : ℝ)
    (hm' : m ≤ 1/2) (hp : 0 ≤ p) (hq : 0 ≤ q)
    (hD : p+q ≤ D) :
    p*m + m*q ≤ D/2 := by
  nlinarith [mul_le_mul_of_nonneg_right hm' (add_nonneg hp hq)]

theorem attenuation (M J E L v : ℝ)
    (hM : 4*M^2 ≤ 1) (hE : 0 ≤ E) (hE' : E ≤ 1)
    (hv : 1-E ≤ v) (hL : 0 ≤ L) (hJ : M^2-J ≤ L) :
    4*M^2-v-4*L ≤ 4*E*J := by
  nlinarith only [mul_le_mul_of_nonneg_left hJ hE,
    mul_le_mul_of_nonneg_left hM (sub_nonneg.mpr hE'),
    mul_le_mul_of_nonneg_right hE' hL, hv]

theorem numerical_gap (d v s w : ℝ) (hw' : w ≤ 8/3)
    (hv' : v ≤ 1/1000000) (hs : 0 ≤ s) (hs' : s^2 = 3*v)
    (hd : (1-1/750 : ℝ)^2 - 3*v - w*s ≤ d) :
    99/100 < d := by
  have hs2 : s ≤ 7/4000 := by nlinarith
  nlinarith only [hd, hv', mul_le_mul hw' hs2 hs (by norm_num : (0:ℝ) ≤ 8/3)]

theorem common_prediction (y x z : ℝ) :
    (x-z)/2 ≤ max |x-y| |z-y| := by
  have h := le_abs_self (x-y)
  have k := neg_le_abs (z-y)
  linarith [le_max_left |x-y| |z-y|, le_max_right |x-y| |z-y|]

theorem midpoint (x : ℝ) (h0 : 0 ≤ x) (h1 : x ≤ 1) :
    |x-1/2| ≤ 1/2 := by
  rw [abs_le]
  constructor <;> linarith

/-- Last normalized error estimate for a halving step in (9).
    x = 2 A η = 1/8, y = 4 A ρ/η = 1/4. -/
theorem halving (k : ℕ) (ρ : ℝ) (hp : 0 ≤ ρ) (hp' : ρ ≤ 1/256) :
    2*(1/8 : ℝ)^(k+1) + 2*ρ*(1/4 : ℝ)^(k+1) < 1 := by
  have h1 := pow_le_one₀ (show (0:ℝ) ≤ 1/8 by norm_num) (show (1:ℝ)/8 ≤ 1 by norm_num) (n := k)
  have h2 := pow_le_one₀ (show (0:ℝ) ≤ 1/4 by norm_num) (show (1:ℝ)/4 ≤ 1 by norm_num) (n := k)
  rw [pow_succ, pow_succ]
  nlinarith only [h1, hp', mul_le_mul_of_nonneg_left h2 hp]

end HistoryGap

#print axioms HistoryGap.hidden_frequency
#print axioms HistoryGap.independent_weighting
#print axioms HistoryGap.attenuation
#print axioms HistoryGap.numerical_gap
#print axioms HistoryGap.common_prediction
#print axioms HistoryGap.midpoint
#print axioms HistoryGap.halving
