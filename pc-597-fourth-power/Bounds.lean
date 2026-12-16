import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace SpinCheck

-- (7) after the Cauchy bound, n >= 2. No division by a random occupancy.
theorem conditional (n D l a : ℝ) (h : 2 ≤ n) (hd : 0 ≤ D)
    (hl : 1 ≤ l) (hcap : a ≤ n) (hsmall : a ≤ 4*n*Real.sqrt D) :
    a ≤ l*D + 8*n*min 1 ((n-1)/l) := by
  have hp : 0 < l := by linarith
  rcases le_total 1 ((n-1)/l) with hh | hh
  · rw [min_eq_left hh]
    nlinarith [mul_nonneg hp.le hd]
  · rw [min_eq_right hh, ← mul_div_assoc]
    rw [add_comm (l*D), ← sub_le_iff_le_add, le_div_iff₀ hp]
    have hh₁ := sq_nonneg (l * Real.sqrt D - 2*n)
    have hh₂ := Real.sq_sqrt hd
    nlinarith [mul_le_mul_of_nonneg_right hsmall hp.le,
      mul_nonneg (show 0 ≤ n by linarith) (show 0 ≤ n-2 by linarith),
      congrArg (fun z : ℝ => l^2*z) hh₂]

-- Direct comparison of shell savings, self-energy and absorption.
theorem shell (x : ℝ) :
    x/8 ≤ (7/8)*x/2 - x/16 - x/4 := by linarith

-- Sign of the exchange plus pair contribution with simultaneous mode growth.
theorem pair (N K : ℝ) (hk : 0 ≤ K) (h : 16*K ≤ N) :
    2*N/5 - (2*Real.sqrt 2/5)*(N-2*K) ≤ -N/16 := by
  have hr : (7:ℝ)/5 ≤ Real.sqrt 2 := by
    nlinarith [Real.sq_sqrt (show (0:ℝ) ≤ 2 by norm_num), Real.sqrt_nonneg (2:ℝ)]
  nlinarith [mul_nonneg (sub_nonneg.mpr hr) (show 0 ≤ N-2*K by linarith)]

theorem balance (a q : ℝ) (ha : 0 < a) (hq : q = a^4) :
    q/a = a^3 := by
  rw [hq, div_eq_iff ha.ne']
  ring
end SpinCheck
