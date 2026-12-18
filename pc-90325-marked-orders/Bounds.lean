import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith

namespace Hub
-- U,V are child masses. x,y are fractions of returning channels.
-- Multiply the merge inequalities through by positive masses.
theorem slack (U V x y : ℚ) :
    (U*x+V*y)*(U*(1-x)+V*(1-y)) -
    (U+V)*(U*(1-x)*x+V*(1-y)*y) = U*V*(x-y)^2 := by ring

theorem forced (U V x y : ℚ) :
    U*(U*(1-x)+V*(1-y)) - (U+V)*U*(1-x)*(1-y) =
      U^2*(1-x)*y + U*V*x*(1-y) := by ring

theorem share (U V x y : ℚ) :
    U*x+V*y-(U+V)*x*y = U*x*(1-y)+V*y*(1-x) := by ring

theorem allocate (h k z lo hi lo' hi' : ℚ)
    (a : lo ≤ hi) (b : lo' ≤ hi') (c : lo+lo' ≤ h+k-z)
    (d : h+k-z ≤ hi+hi') (e : hi ≤ h) (f : hi' ≤ k) :
    ∃ u v : ℚ, lo ≤ u ∧ u ≤ hi ∧ lo' ≤ v ∧ v ≤ hi' ∧
      0 ≤ h-u ∧ 0 ≤ k-v ∧ (h-u)+(k-v)=z := by
  by_cases g : lo+hi' ≤ h+k-z
  · refine ⟨h+k-z-hi', hi', ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩ <;> linarith
  · refine ⟨lo, h+k-z-lo, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩ <;> linarith

theorem cross (a c t : ℚ) :
    t*(a+c)+(1-c)*t=t*(1+a) := by ring

end Hub
