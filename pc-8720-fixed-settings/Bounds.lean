import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace Detection

-- Arithmetic of the masks. Counts and probabilities are embedded in the rationals.
theorem slack (m n a b c : ℚ) :
    (m-1)*(a-c)+(n-1)*(b-c)-(m-1)*(n-1)*c =
    (m-1)*a+(n-1)*b-(m*n-1)*c := by ring

theorem fill (m n a b c u v : ℚ) (h : u+v=c) :
    n*u+m*v+(a-c-(n-1)*u)+(b-c-(m-1)*v)+(1-a-b+c) = 1 ∧
    n*u+v+(a-c-(n-1)*u)=a ∧
    u+m*v+(b-c-(m-1)*v)=b := by
  constructor
  · linarith
  constructor <;> linarith

theorem oneColumn (m n r : ℚ) (hn : 1 ≤ n) (hr : r ≤ m) :
    (m*n-1)*r ≤ n*(m-1)*r + m*(n-1) := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hn) (sub_nonneg.mpr hr)]

theorem penalty (c bad divisor : ℚ) (hd : 0 < divisor)
    (h : c * divisor ≤ 4 * bad * divisor) : c ≤ 4 * bad := by
  exact le_of_mul_le_mul_right h hd

theorem strict_test (w x y z t : ℚ)
    (hw : 3*t < 4*w) (hx : 3*t < 4*x) (hy : 3*t < 4*y)
    (hz : 3*t < 4*z) : 3*t < w+x+y+z := by linarith

theorem symmetric (m n e h : ℚ) (hh : (m*n-1)*h = m+n-2) :
    (m*n-1)*e^2 - ((m-1)*e+(n-1)*e) = (m*n-1)*e*(e-h) := by
  linarith [congrArg (fun x : ℚ => e * x) hh]

end Detection
