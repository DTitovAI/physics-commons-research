import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace SurfaceSigns

-- Integrated reflected resolvents, cleared of denominators.
theorem reflection (r t : ℝ) :
    (r-t)*(t^2-r^2)=(r+t)*(2*r*t-t^2-r^2) := by ring

-- The arcsine moment values for two occupied sides.
theorem both (a b : ℝ) :
    a^2+b^2-2*(3/8*a^2+2*(1/8)*a*b+3/8*b^2)=(a-b)^2/4 := by ring

-- Pointwise secant gap for the entire interval, including turning levels.
theorem secant (a b s : ℝ) (lo : 0 ≤ s) (hi : s ≤ 1) :
    s*(max a 0)^2+(1-s)*(max b 0)^2-(max (s*a+(1-s)*b) 0)^2 ≥
      s*(1-s)*(max a 0-max b 0)^2 := by
  have hn : 0 ≤ 1-s := by linarith
  have hu : max (s*a+(1-s)*b) 0 ≤ s*max a 0+(1-s)*max b 0 := by
    apply max_le
    · exact add_le_add (mul_le_mul_of_nonneg_left (le_max_left a 0) lo)
        (mul_le_mul_of_nonneg_left (le_max_left b 0) hn)
    · exact add_nonneg (mul_nonneg lo (le_max_right a 0))
        (mul_nonneg hn (le_max_right b 0))
  have hh := pow_le_pow_left₀ (le_max_right _ _) hu 2
  linarith only [hh]

end SurfaceSigns
