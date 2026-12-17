import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

/- Auxiliary real identities in the tail test. No PDE formalization. -/
namespace Tail
theorem completeSquare (n r q a f : ℝ) :
  2*n*q * (2*r*(n*q*a^2 - f*a)) + r*f^2 =
  r * (2*n*q*a - f)^2 := by ring

theorem criticalTangent (b : ℝ) :
  1 - b * (3/2 - (9/4)*(b - 2/3)) = (1 - (3/2)*b)^2 := by ring

theorem criticalGap (b e : ℝ) (hb : 0 ≤ b) (he : b - 2/3 ≤ e) :
    b*(3/2 - (9/4)*e) ≤ 1 := by
  have h := mul_nonneg hb (sub_nonneg.mpr he)
  nlinarith [sq_nonneg (1 - (3/2)*b)]

theorem spectralBand (x : ℝ) :
    (x-3/2)^2 = x^2 - 3*x + 9/4 := by ring

theorem slope (p q w : ℝ) (hq : q ≤ 2*p + w) :
    3*q ≤ 2*(p+q) + w := by linarith

theorem bandSeparation (d e h : ℝ) (hd : 0 < d)
    (hgap : (3/2 - e)*h > (3/2 + e)) :
    (3/2 + e)*d < (3/2 - e)*(h*d) := by
  nlinarith [mul_pos (sub_pos.mpr hgap) hd]

end Tail
