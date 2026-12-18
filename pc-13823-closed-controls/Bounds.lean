import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace ClosedWire
-- Scalar identities for two nonnegative transfer matrices with equal row norms.
theorem transfer (a b c d : ℚ) :
    (a*c+b*d)^2 + (a*d+b*c)^2 =
      (a^2+b^2)*(c^2+d^2) + 4*a*b*c*d := by ring

theorem closing (a b c d : ℚ) (h : a^2+b^2=1) (k : c^2+d^2=1) :
    a*c+b*d ≤ 1 := by
  nlinarith [sq_nonneg (a-c), sq_nonneg (b-d)]

theorem slack (a b : ℚ) (h : a^2+b^2=1) : (a+b)^2 ≤ 2 := by
  nlinarith [sq_nonneg (a-b)]

theorem eigenproducts (a b c d : ℚ) :
    ((a+b)*(c+d)+(a-b)*(c-d))/2 = a*c+b*d := by ring

theorem variance (x μ : ℚ) : (x-μ)^2=x^2-2*μ*x+μ^2 := by ring

end ClosedWire
