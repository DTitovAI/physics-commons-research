import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.FieldSimp

/- Algebraic steps in the pressure certificate. -/
namespace Pressure

theorem coupled (A B e a y z u v : ℝ) (ha : 0 < a) (hA : 0 < A)
    (hD : 0 < A*B - e^2/4) :
    y*u + z*v - a*(A*u^2+B*v^2-e*u*v) ≤
      (B*y^2+e*y*z+A*z^2)/(4*a*(A*B-e^2/4)) := by
  apply (le_div_iff₀ (by positivity : 0 < 4*a*(A*B-e^2/4))).2
  apply le_of_mul_le_mul_left _ hA
  have h := mul_nonneg hD.le (sq_nonneg (y-2*a*A*u+a*e*v))
  have k := sq_nonneg (A*z + e*y/2 - 2*a*(A*B-e^2/4)*v)
  linarith only [h,k]

theorem single (C a x y u v : ℝ) (hC : 0 < C) (ha : 0 < a) :
    x*u + y*v - a*C*(u^2+v^2) ≤ (x^2+y^2)/(4*a*C) := by
  apply (le_div_iff₀ (by positivity : 0 < 4*a*C)).2
  linarith only [sq_nonneg (x-2*a*C*u), sq_nonneg (y-2*a*C*v)]

theorem reducedPositive (A B e : ℝ) (hA : 0 < A) (hD : 0 < A*B-e^2/4) :
    0 < A+B-e := by
  have h : 0 < A*(A+B-e) := by linarith only [hD,sq_nonneg (A-e/2)]
  exact pos_of_mul_pos_right h hA.le

theorem massEnd (m h u v cap : ℝ) (hm : 1 ≤ m) (hh : m ≤ h)
    (l : u+v ≤ cap) (r : u*h+v ≤ cap) : u*m+v ≤ cap := by
  rcases le_total 0 u with hu | hu
  · linarith only [r, mul_le_mul_of_nonneg_left hh hu]
  · nlinarith only [l, mul_le_mul_of_nonpos_left hm hu]

theorem friction (w f : ℝ) (hw : 0 < w)
    (h : w - 10000/3497*f ≤ -3323883/200000000000) :
    3497/10000 < f/w := by
  apply (lt_div_iff₀ hw).2
  linarith

end Pressure
