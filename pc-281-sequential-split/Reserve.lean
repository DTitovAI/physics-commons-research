import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/- Local algebra for the causal model. -/
namespace WernerReserve
theorem capacity (a b x y s z c r : ℝ)
    (h : a = c*(1-r)) (k : b = c*(1+r)) (j : x = s*z) :
    a*(1+y+x)+b*(1+y-x) = 2*c*(1+y-r*s*z) := by
  rw [h,k,j]
  ring

theorem gain (s t r c F : ℝ) (h : F*t=1-s/2)
    (k : t*(1-s/2) = 2*r*(1/2-s/3)) :
    c*(1/2-s/3)-(2*c*r)*F*t^2/4 = c*(1-r^2)*(1/2-s/3) := by
  linarith only [congrArg (fun x : ℝ => c*r*t*x) h, congrArg (fun x : ℝ => c*r*x) k]

theorem childMean (u x A B v : ℝ) (h : B/3+(A-B)*(91/200) = v) :
    v*u-A*u/3+B*x/3+(A-B)*(x/3+(73/600)*(x-u)) = v*x := by
  linarith only [congrArg (fun y : ℝ => (x-u)*y) h]

theorem schedule (v x : ℝ) :
    let A := 3*v*(1-(73/273)*x)
    let B := 3*v*(1-x)
    B/3+(A-B)*(91/200) = v := by
  dsimp
  ring

theorem thresholds : (1:ℝ)/(3-73/273) = 273/746 ∧ (3656:ℝ)/10000 < 273/746 := by
  norm_num
end WernerReserve
