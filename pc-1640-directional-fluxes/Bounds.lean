import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/- Local scalar algebra for the two-component model, not a formal PDE proof. -/
namespace DirectionalFlux

theorem dissipative_pair (x y l a : ℝ) (h : l ≤ a) (h' : -l ≤ a) :
    (1-a)*(x^2+y^2) ≤ x^2+2*l*x*y+y^2 := by
  nlinarith [mul_nonneg (sub_nonneg.mpr h) (sq_nonneg (x-y)),
    mul_nonneg (sub_nonneg.mpr h') (sq_nonneg (x+y))]

theorem shear_decoupling (z w l : ℝ) :
    (z-l*w)+l*(w-l*z) = (1-l^2)*z := by ring

theorem horizontal_force (b d r z y : ℝ) (h : r^2 = b^2+d^2) :
    b*(b*z-d*y) + d*(b*y+d*z) = r^2*z := by
  rw [h]
  ring

theorem cancel_cross (a nu l b d z q u p : ℝ) (h : 2*b*a = l*nu) :
    a*(d+2*b*z) + a*q - nu*p - nu*l*(z-u)
      = a*(d+q) + l*nu*u - nu*p := by
  nlinarith [congrArg (fun t : ℝ => t*z) h]

theorem dissipation_change (A B e : ℝ) (h : A-B ≤ e) (hs : 0 ≤ A+B)
    (he : 0 ≤ e) (ht : A+B ≤ 2+e) : A^2-B^2 ≤ (2+e)*e := by
  nlinarith [mul_nonneg (sub_nonneg.mpr h) hs, mul_nonneg he (sub_nonneg.mpr ht)]

theorem test_interval (w lo hi c d a r : ℝ) (h0 : 0 ≤ w) (h1 : w ≤ 1)
    (ha : a = w*lo+(1-w)*hi)
    (hl : c+d*lo ≤ r) (hh : c+d*hi ≤ r) : c+d*a ≤ r := by
  rw [ha]
  nlinarith [mul_nonneg h0 (sub_nonneg.mpr hl),
    mul_nonneg (sub_nonneg.mpr h1) (sub_nonneg.mpr hh)]

theorem stationary_consequence (low high energy : ℝ)
    (h : high + low = energy) : energy - low = high := by linarith

end DirectionalFlux
