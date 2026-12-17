import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith

namespace Layer
theorem residual_increment (u b : ℝ) :
    (u+b)*(u-b) = u^2-b^2 := by ring

theorem cubic_trace (a b c d e f : ℝ) (h : a*c+b*d=0) :
    (a*c+b*d)*(e^2+f^2) = 0 := by rw [h, zero_mul]

-- The two scalar jump equations imply zero residual for each
-- component if the full normal magnetic field is nonzero.
theorem crossing (u b v h : ℝ) (hn : h ≠ 0)
    (mom : v*u=h*b) (inductEq : v*b=h*u) :
    u^2-b^2=0 := by
  apply (mul_eq_zero.mp (show h*(u^2-b^2)=0 by
      linear_combination b*mom - u*inductEq)).resolve_left hn

theorem induction_step (p q u v : ℝ) :
    (p+u)^2 + (q+v)^2 + (p-u)^2 + (q-v)^2 =
    2*(p^2+q^2+u^2+v^2) := by ring

theorem cancellation (a rho e : ℝ) (h : rho*e=a) :
    -a+rho*e=0 := by rw [h, neg_add_cancel]
end Layer
