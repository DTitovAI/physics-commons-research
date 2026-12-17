import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace BoundaryPort

theorem odd_sign (t : ℝ) :
    (4+2*t)*(2+2*t) - (3+2*t)^2 = -1 := by ring

theorem even_sign (t : ℝ) :
    (5+2*t)*(2+2*t) - (3+2*t)^2 = 1+2*t := by ring

theorem mixed_bound (a b c d f : ℝ)
    (ha : a ≤ f) (hb : b ≤ f) (hc : -f ≤ c) (hd : -f ≤ d) :
    a+b-c-d ≤ 4*f := by linarith

theorem top_gap (e₁ e₂ rotated incident : ℝ)
    (hvariational : rotated ≤ e₂) (hlocal : e₁ - rotated ≤ 2*incident) :
    e₁ - e₂ ≤ 2*incident := by linarith

theorem perturbation (e₁ e₂ a b err c : ℝ)
    (hu : e₁ ≤ a + err) (hl : b - err ≤ e₂)
    (hgap : a - b ≤ 2*c) : (e₁ - e₂)/2 - c ≤ err := by linarith

end BoundaryPort
