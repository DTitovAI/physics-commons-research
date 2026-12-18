import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith

namespace Cell

theorem identity (p z d : ℚ) (h : d * (1 - p*z) = p - z) :
    (1+d)*(1-p)*(1+z) = (1-d)*(1+p)*(1-z) := by
  linarith only [h]

theorem perturbation (p z d t : ℚ) (h : d * (1 - p*z) = p - z) :
    (1+(d+t))*(1-p)*(1+z) - (1-(d+t))*(1+p)*(1-z) =
    2*t*(1-p*z) := by
  linarith only [h]

theorem rangeCheck (p z : ℚ) (hlt : z < p) (hp : p < 1) (hz : -1 < z) :
    0 < p - z ∧ p - z < 1 - p*z := by
  constructor
  · linarith
  · have h : 0 < (1-p)*(1+z) := mul_pos (by linarith) (by linarith)
    linarith

theorem terminals (d e : ℚ) :
    (1+d)*(1+e)+(1+d)*(1-e)+(1-d)*(1+e)+(1-d)*(1-e)=4 := by
  ring

end Cell
