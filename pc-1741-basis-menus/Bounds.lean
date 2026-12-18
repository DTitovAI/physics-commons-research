import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/- Scalar inequalities in the approximation and density arguments. -/
namespace BasisVisibility

theorem derivative_bound (x y z w d : ℝ)
    (a : 1-d ≤ x) (b : 1-d ≤ y) (c : 1-d ≤ z) (e : 1-d ≤ w)
    (f : x ≤ 1) (g : y ≤ 1) (h : z ≤ 1) (i : w ≤ 1) :
    -2*d ≤ x+y-3*z/2-w/2 ∧ x+y-3*z/2-w/2 ≤ 2*d := by
  constructor <;> linarith

theorem chord (x y : ℝ) : x*y ≤ (x+y)^2/4 := by
  nlinarith [sq_nonneg (x-y)]

theorem mesh (q d p u : ℝ) :
    q*(2*d)/8*(p*u/2)^2 = q*d*p^2*u^2/16 := by ring

theorem compress (a b u v : ℝ) (h : a ≤ b) (hv : 0 ≤ v) :
    (1-b)*((1-a)*u+a*v) ≤ (1-a)*((1-b)*u+b*v) := by
  nlinarith [mul_nonneg (sub_nonneg.mpr h) hv]

theorem near_contact (q k t e r : ℝ) (hk : 0 ≤ k) (ht : 0 ≤ t) (hu : t < 1)
    (h : (1-t)*q + t*k ≤ (1-t)*(1-e)*r) :
    q ≤ (1-e)*r := by
  apply le_of_mul_le_mul_left _ (sub_pos.mpr hu)
  linarith [mul_nonneg ht hk]

theorem sufficient (h loss δ α : ℝ) (hd : 0 ≤ δ)
    (hh : 1-α/2 ≤ h) (g : loss ≤ (1-α)*δ + α/2*δ) :
    (1-δ)*h ≤ h-loss := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hh) hd]

theorem qutrit : (2:ℝ)^3 * (6*1*2/6) = 16 := by ring

end BasisVisibility
