import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace ConditionalScores

-- Rational algebra only. All bounds entering these steps are explicit.
theorem combine (gap obs slope loss integ : ℚ)
    (h₁ : gap - obs ≤ slope + loss) (h₂ : slope ≤ 2 * integ) :
    gap ≤ obs + loss + 2 * integ := by linarith

theorem cubicscale (s d t v obs gap : ℚ) (hs : 0 < s)
    (h₁ : d*t = s^3) (h₂ : v*s = 2*d*t)
    (h₃ : gap ≤ obs + 2*s^2 + v) :
    gap ≤ obs + 4*s^2 := by
  have hv : v = 2*s^2 := by
    apply mul_right_cancel₀ hs.ne'
    rw [h₂]
    calc
      _ = 2*(d*t) := by ring
      _ = _ := by rw [h₁]; ring
  linarith

theorem cycle_lower (u : ℚ) (hu : 0 ≤ u) (hh : u ≤ 1/2) :
    u / 128 ≤ (1/8:ℚ)^2*u*(1-u) := by
  nlinarith [mul_nonneg hu (sub_nonneg.mpr hh)]

theorem variance_proxy (q : ℚ) (hlo : 1/4 ≤ q) (hhi : q ≤ 3/4) :
    3/16 ≤ q*(1-q) := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hlo) (sub_nonneg.mpr hhi)]

theorem witness (x y u w gap : ℚ) (hu : 0 ≤ u) (hw : w/2 ≤ u)
    (hv : u ≤ w) (hx : x ≤ u^2/3) (hy : y ≤ u^2/3) (hg : u/128 ≤ gap) :
    x+y ≤ w^2 ∧ w/256 ≤ gap := by
  constructor
  · nlinarith [sq_nonneg u]
  · linarith

end ConditionalScores
