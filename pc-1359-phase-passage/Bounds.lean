import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

/- Scalar calculations for the low-state rate split and affine criterion only. -/
namespace PhasePassage

theorem split (r l a c b : ℝ) (hr : 0 < r)
    (hb : b = (1-l/r)*a-c) :
    r * (((1+b)/2)*(a-(c+1)) + ((1-b)/2)*(a-(c-1))) = l*a := by
  have h : r * (l/r) = l := mul_div_cancel₀ l hr.ne'
  rw [hb]
  calc
    _ = r * (l/r) * a := by ring
    _ = _ := by rw [h]

theorem difference (b c a : ℝ) :
    ((1+b)/2)*(c+1-a) - ((1-b)/2)*(c-1-a) = 1-b*(a-c) := by ring

theorem time_order (t s tmin d e : ℝ) (hd : 0 < d) (ht : tmin ≤ t) (h : t < s)
    (h0 : 0 ≤ e + d*tmin) :
    2*e*t+d*t^2 < 2*e*s+d*s^2 := by
  have hp : 0 < 2*e + d*(s+t) := by
    nlinarith [mul_pos hd (sub_pos.mpr h), mul_nonneg hd.le (sub_nonneg.mpr ht)]
  nlinarith [mul_pos (sub_pos.mpr h) hp]

theorem escape (z d : ℝ) (hz : 0 < z) (hd : 0 < d) :
    0 < (z+d)^2-z^2 := by nlinarith
end PhasePassage
