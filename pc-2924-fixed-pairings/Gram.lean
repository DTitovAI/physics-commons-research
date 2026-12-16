import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum

namespace Gram
variable {R : Type} [Ring R]
theorem tilted (x z : R) (hx : x*x=1) (hz : z*z=1) :
    (x+z)*(x-z)+(x-z)*(x+z)=0 ∧ (x+z)*(x+z)+(x-z)*(x-z)=4 := by
  constructor
  · calc
      _ = 2*(x*x-z*z) := by noncomm_ring
      _ = 0 := by rw [hx,hz,sub_self,mul_zero]
  · calc
      _ = 2*(x*x+z*z) := by noncomm_ring
      _ = 4 := by rw [hx,hz]; norm_num

theorem orientation (e a b u v : ℝ) (ha : a^2 ≤ 144*e^2)
    (hb : b^2 ≤ 144*e^2) (h : a*b-u*v ≤ -1+9*e^2/2) :
    1-149*e^2 ≤ u*v := by
  nlinarith [sq_nonneg (a+b), sq_nonneg e]

theorem small (e s w N : ℝ) (hs : 1 ≤ s) (hw : 1 ≤ w) (hn : 2 ≤ N)
    (h : N*(s^2+w)*e^2 < 4/100000) :
    s*e ≤ 1/100 ∧ N*e^2 < 2/100000 := by
  have h1 : 2 ≤ s^2+w := by nlinarith
  have h2 : 0 ≤ s^2+w := by linarith
  have h3 : 0 ≤ N := by linarith
  have h4 : s^2 ≤ N*(s^2+w) := by
    nlinarith [mul_nonneg (sub_nonneg.mpr hn) h2]
  have h5 : 2*N ≤ N*(s^2+w) := by
    nlinarith [mul_nonneg (sub_nonneg.mpr h1) h3]
  constructor
  · nlinarith [mul_le_mul_of_nonneg_right h4 (sq_nonneg e), sq_nonneg (s*e-1/100)]
  · nlinarith [mul_le_mul_of_nonneg_right h5 (sq_nonneg e)]

theorem finalEstimate (r s w v : ℝ) (hs : 1 ≤ s) (hw : 1 ≤ w)
    (hr : r^2 ≤ 300*s^2+3*w) (hv : v^2 ≤ 2) :
    4*(r/2+(32*s+19)*v/2+30)^2 ≤ 100000*(s^2+w) := by
  have h1 : (32*s+19)^2 ≤ (51*s)^2 := by nlinarith
  have h2 := mul_le_mul_of_nonneg_left hv (sq_nonneg (32*s+19))
  nlinarith [sq_nonneg (r-(32*s+19)*v), sq_nonneg (r-60),
    sq_nonneg ((32*s+19)*v-60),sq_nonneg s]

end Gram
#print axioms Gram.tilted
#print axioms Gram.orientation
#print axioms Gram.small
#print axioms Gram.finalEstimate
