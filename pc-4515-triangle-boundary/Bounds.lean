import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace TriangleTest

variable {F : Type*} [Field F] [LinearOrder F] [IsStrictOrderedRing F]

theorem eliminate (x z u v w p a r : F)
    (hw : w = 1-u-v) (h1 : (w-p)*(a-x) = r+p^2-u*z)
    (h2 : (v-p)*(a-z) = r+p^2-u*x) :
    (2*a-x-z)*(r+p^2) =
    (1-2*p)*(a-x)*(a-z)+u*x*z-u*(a-x-z)^2 := by
  rw [hw] at h1
  linarith only [congrArg (fun t => (a-z)*t) h1, congrArg (fun t => (a-x)*t) h2]

theorem envelope (x z h m u p a q r : F)
    (hh : x+z = 2*h) (hq : q = u*x*z)
    (hu : 0 ≤ u) (hm : 0 ≤ m) (ha : h < a)
    (he : (2*a-x-z)*(r+p^2) = m*(a-x)*(a-z)+u*x*z-u*(a-x-z)^2) :
    m*h^3+(2*(r+p^2)-m*a)*h^2-3*q*h+a*q ≤ 0 := by
  have hv : z = 2*h-x := by linarith
  rw [hq,hv]
  rw [hv] at he
  have hb := mul_nonneg (sq_nonneg (h-x))
    (add_nonneg (mul_nonneg hm (sq_nonneg h)) (mul_nonneg hu (sq_nonneg (a-2*h))))
  by_contra! hp
  have hj := mul_pos (sub_pos.mpr ha) hp
  have hid : (a-h)*(m*h^3+(2*(r+p^2)-m*a)*h^2-3*(u*x*(2*h-x))*h+a*(u*x*(2*h-x)))
      + (h-x)^2 * (m*h^2+u*(a-2*h)^2) = 0 := by
    linarith only [congrArg (fun t => h^2*t) he]
  linarith

theorem excluded (h r : F) (hh : 0 ≤ h) (hr : 65/6912 ≤ r) :
    0 < (11/36)*h^3+(2*(r+(25/72)^2)-(11/36)*(47/72))*h^2
      -3*(353/6912)*h+(47/72)*(353/6912) := by
  have h1 := mul_nonneg (sq_nonneg (h-15/43))
    (show 0 ≤ (11/36)*h+40667/148608 by linarith)
  have h2 := mul_nonneg (sub_nonneg.mpr hr) (sq_nonneg h)
  linarith

end TriangleTest
