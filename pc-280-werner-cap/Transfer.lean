import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/- Algebraic checks used in the written argument. -/
namespace WernerTransfer
theorem binary (a b l : ℝ) (h : l ^ 2 ≤ 1) :
    ((a+b)*l)^2 ≤ a^2+b^2-2*a*b*(1-2*l^2) := by
  nlinarith [mul_nonneg (sq_nonneg (a-b)) (sub_nonneg.mpr h)]

theorem edge (A β c w s k D m z l : ℝ) (h : c = A+β/3)
    (g : D*(k-s) = c*m-w) :
    A*l-w*(z+1/3)+(β/3+D*z)*(l-k) =
    c*s-(w+β*k)/3+(c+D*z)*(l-s)-c*m*z := by
  subst c
  linarith only [congrArg (fun t : ℝ => z*t) g]

theorem residual (c m z D y : ℝ) (hp : 0 ≤ c + D*z)
    (hm : 0 ≤ m) (ht : m*z*(1-3*z) ≤ y)
    (hk : 3*c ≤ D*(1-3*z)) :
    0 ≤ (c+D*z)*y-c*m*z := by
  have h := mul_le_mul_of_nonneg_left ht hp
  have h' := mul_nonneg (mul_nonneg hm (sq_nonneg z)) (sub_nonneg.mpr hk)
  linarith only [h,h']

theorem longEdge (d r u : ℝ) (h : d^2 = 3/4) :
    (2*(1/4-u)+(d+1/4))*r =
    (3*(1/4-u)+(d+1/4))*(r*d)+(3*d-2)*r*u := by
  linarith only [congrArg (fun t : ℝ => r*t) h]
end WernerTransfer
