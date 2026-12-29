import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith

/- OpenPhysics-Bench 70. Scalar consequences in the purity argument.
   This file checks implications conditional on the analytic inequalities.
   It does not assert the unrestricted APPT conjecture. -/
namespace PurityBounds

theorem bootstrap (y d : ℝ)
    (hy : 0 ≤ y) (hd : d ≤ 1/50)
    (hfirst : (38/1000)*y ≤ d)
    (h : y * (48/100 - (708/1000)*y) ≤ d) :
    y ≤ (23/10)*d := by
  have a : y ≤ 10/19 := by linarith
  have b : y ≤ 19/100 := by
    linarith [mul_le_mul_of_nonneg_left a hy]
  have c : y ≤ 6/100 := by
    linarith [mul_le_mul_of_nonneg_left b hy]
  have e : y ≤ 46/1000 := by
    linarith [mul_le_mul_of_nonneg_left c hy]
  linarith [mul_le_mul_of_nonneg_left e hy]

theorem pure_error (y d t : ℝ)
    (hy : 0 ≤ y) (ht : 0 ≤ t) (hd : 0 ≤ d) (hmax : d ≤ 1/50)
    (hb : y ≤ (23/10)*d) (hid : (165/100)*t ≤ d + y^2) :
    y^2 + t^2 ≤ ((5/2)*d)^2 := by
  have a : y^2 ≤ ((23/10)*d)^2 := by nlinarith
  have b : t ≤ (7/10)*d := by nlinarith [mul_le_mul_of_nonneg_left hmax hd]
  nlinarith

theorem rotated_error (d r z : ℝ)
    (hd : d ≤ 1/50) (hr : 1-r ≤ (63/100)*d) (hz : 0 ≤ z)
    (hid : r*z ≤ ((2402/1000)*d)^2 - (1-r)*(1-r-d)) :
    z ≤ ((5/2)*d)^2 := by
  have a : 9874/10000 ≤ r := by linarith
  nlinarith [mul_le_mul_of_nonneg_right a hz, sq_nonneg (1-r-d/2)]

theorem detection (d s : ℝ) (hd : 0 ≤ d)
    (h : s^2 + d ≤ 1/25) :
    d * ((5/2)^2*d - 1 + 2*(5/2)*s) ≤ 0 := by
  apply mul_nonpos_of_nonneg_of_nonpos hd
  have hs : s ≤ 1/5 := by nlinarith
  nlinarith [sq_nonneg (s-1/5)]

theorem window (T : ℝ) (h : 1 < T * (50/49)) : 1-T < 1/50 := by
  linarith

end PurityBounds
