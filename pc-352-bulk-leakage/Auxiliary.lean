import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace PXPShell

theorem mixed (a b c d : ℝ) :
    (1-a-c)-(1-a-d)-(0-b-c)+(1/3-b-d) = (1/3 : ℝ) := by ring

theorem minimize (a b c x : ℝ) :
    4*a*(a*x^2 + b*x + c) ≥ 4*a*c - b^2 := by
  have sq : (0:ℝ) ≤ (2*a*x+b)^2 := sq_nonneg _
  nlinarith

theorem minimum_point (a b c x : ℝ) (h : 2*a*x = -b) :
    4*a*(a*x^2 + b*x + c) = 4*a*c - b^2 := by
  have h0 : 2*a*x+b = 0 := by linarith
  have h1 : (2*a*x+b)^2 = 0 := by rw [h0]; norm_num
  nlinarith

theorem shell (z y s q v : ℝ)
    (hz : 0 < z) (hy : 0 < y)
    (hv : z^2*v = z*q-s^2) :
    z*y*(z/y*v) = z*q - s^2 := by
  calc
    _ = z^2*v := by field_simp
    _ = _ := hv

end PXPShell
