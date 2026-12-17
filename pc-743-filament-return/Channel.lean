import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity


namespace Channel

theorem local_hessian (b c db dc : ℝ) :
    b^2*dc^2-2*b*c*dc*db+c^2*db^2=(b*dc-c*db)^2 := by ring

-- Mixed-stress terms can have either sign. Recover the lower bound after
-- integrating the Stokes return identity and applying Cauchy-Schwarz.
theorem required_return (a beta w r self rest acc cross inert : ℝ)
    (ha : 0 < a) (hr : 0 ≤ r)
    (law : beta*w = -a*self^2 - a*cross - r*inert)
    (hc : -cross ≤ self*rest) (hi : -inert ≤ self*acc) :
    a*self^2 + beta*w - r*self*acc ≤ a*self*rest := by
  linarith [mul_le_mul_of_nonneg_left hc ha.le, mul_le_mul_of_nonneg_left hi hr]

theorem planar_cancellation (lifted left right base err k dot : ℝ)
    (hh : lifted=base+k^2*dot) (hl : left= -k^2*dot)
    (hr : right= -k^2*dot) :
    lifted+left+right+err = base-k^2*dot+err := by
  rw [hh,hl,hr]
  ring

theorem deficit (need planar planeErr inert mixed normal : ℝ)
    (hb : |need-planar| ≤ planeErr+inert+mixed+normal)
    (hp : need > planar+planeErr+inert) : 0 < mixed+normal := by
  linarith [le_abs_self (need-planar)]

end Channel
