import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace NuclearStencil

def diff (f : ℝ → ℝ) (x h : ℝ) :=
  f (x+3*h) - 3*f (x+2*h) + 3*f (x+h) - f x

theorem cubic (a b c d x h : ℝ) :
    diff (fun y => a+b*y+c*y^2+d*y^3) x h = 6*d*h^3 := by
  unfold diff
  ring

theorem robust (f : ℝ → ℝ) (a b c d x h err : ℝ)
    (h0 : a+b*x+c*x^2+d*x^3 - err ≤ f x)
    (h1 : f (x+h) ≤ a+b*(x+h)+c*(x+h)^2+d*(x+h)^3 + err)
    (h2 : a+b*(x+2*h)+c*(x+2*h)^2+d*(x+2*h)^3 - err ≤ f (x+2*h))
    (h3 : f (x+3*h) ≤ a+b*(x+3*h)+c*(x+3*h)^2+d*(x+3*h)^3 + err)
    (margin : 6*d*h^3+8*err < 0) :
    diff f x h < 0 := by
  have aux := cubic a b c d x h
  unfold diff at *
  linarith

theorem vertexMoment : ((1:ℝ)^3 + 2 * (-1/2)^3)/3 = 1/4 := by
  norm_num

end NuclearStencil
