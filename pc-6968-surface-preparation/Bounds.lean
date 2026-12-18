import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.NormNum

/- Scalar ingredients only. -/
namespace FreeSurface

-- Section 2, switch reduction.
theorem switch (s a t z : ℝ) :
    -s + (s*z - 1/2 * ((1-z)/2) * s*a*t) =
    -((1-z)/2)*(2*s + 1/2*s*a*t) := by ring

-- Section 3, deletion recursion slack.
theorem radius :
    (3:ℝ) * (1/10000) / (1-12*500*(1/10000)) < 1/501 := by norm_num

-- Sections 4 and 5, case of two opposite membrane pairs.
theorem classical (a b c d : ℝ) (h : a^2+b^2 ≤ 1) (k : c^2+d^2 ≤ 1) :
    (2 + a*c + b*d) / 4 ≤ 3/4 := by
  nlinarith [sq_nonneg (a-c), sq_nonneg (b-d)]

theorem thermal (x z e : ℝ) (hx : 1-2*e ≤ x) (hz : 1-2*e ≤ z) :
    1 - e ≤ (2 + x + z) / 4 := by linarith

theorem separation (p q e : ℝ) (hp : 1-e ≤ p) (hq : q ≤ 3/4) :
    1/4 - e ≤ p-q := by linarith

end FreeSurface
