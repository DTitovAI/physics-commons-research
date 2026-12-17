import Mathlib.Tactic.NoncommRing
import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith

namespace LocalFlow

-- Four times the associator rearrangement, valid without commutation.
theorem sandwich {A : Type*} [Ring A] (b d e : A) :
    (b*d+d*b)*e+e*(b*d+d*b) =
    (d*b*e+e*b*d)+(d*b*e+e*b*d)+
    ((b*d-d*b)*e-e*(b*d-d*b)) := by
  noncomm_ring

theorem comm_symm {A : Type*} [Ring A] (g x y : A) :
    g*(x*y+y*x)-(x*y+y*x)*g =
    (g*x-x*g)*y+y*(g*x-x*g)+x*(g*y-y*g)+(g*y-y*g)*x := by
  noncomm_ring

theorem power_budget (d a r : ℝ) (hd : 0 < d) (ha : 2*d < a)
    (hr : d < r*(2*a-d)) :
    d + r*(d-2*a)<0 ∧ 2*(d-a) ≤ d/2-a ∧ d < 2*a-d := by
  constructor
  · nlinarith
  · constructor <;> linarith

theorem resolvent_margin (w : ℝ) (hw : w ≤ 1/16) :
    0 < 1-2*w ∧ w/(1-2*w) ≤ 1/4 := by
  have h : 0 < 1-2*w := by linarith
  exact ⟨h, (div_le_iff₀ h).mpr (by linarith)⟩

end LocalFlow
