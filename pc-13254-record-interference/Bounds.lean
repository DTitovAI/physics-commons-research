import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

/- Auxiliary real inequalities for the record affinity and repeated trials. -/
namespace RecordAffinity

theorem circleSupport (u v t y : ℝ) (h : u^2 + v^2 = 1) :
    (u+t*y*v)^2 ≤ 1+(t*y)^2 := by
  calc
    _ ≤ (u+t*y*v)^2 + (v-t*y*u)^2 := by
      linarith [sq_nonneg (v-t*y*u)]
    _ = (u^2+v^2)*(1+(t*y)^2) := by ring
    _ = _ := by rw [h, one_mul]

theorem concaveInterpolation (a b w : ℝ) (hw : 0 ≤ w) (h : w ≤ 1) :
    ((1-w)*a+w*b)^2 ≤ (1-w)*a^2+w*b^2 := by
  have hh : 0 ≤ w*(1-w)*(b-a)^2 :=
    mul_nonneg (mul_nonneg hw (by linarith)) (sq_nonneg _)
  linarith

theorem oddCancel (D E q s : ℝ) (r : ℕ)
    (h : s*E^(2*r+1) = q*D^(2*r+1)) :
    q*D^(2*r+1) + s*(-E)^(2*r+1) = 0 := by
  have he : (-E)^(2*r+1) = -(E^(2*r+1)) := by
    rw [pow_succ, pow_succ E, pow_mul, pow_mul E, neg_sq, mul_neg]
  rw [he, mul_neg, h]
  ring

theorem evenPayment (D E q s : ℝ) (r : ℕ)
    (h : s*E^(2*r+1) = q*D^(2*r+1)) :
    E*(q*D^(2*r)+s*E^(2*r)) = q*(E+D)*D^(2*r) := by
  rw [pow_succ, pow_succ] at h
  linarith

theorem purificationStep (a e : ℝ) (ha : a^2 ≤ 1) (he : 0 ≤ e) :
    1-(a*(1-e))^2 ≤ (1-a^2)+2*e := by
  have h : 0 ≤ (1-a^2)*e := mul_nonneg (by linarith) he
  nlinarith [sq_nonneg (a*e)]

end RecordAffinity
