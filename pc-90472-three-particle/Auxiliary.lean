import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace ThreeParticle

noncomputable def charge (x y z : ℝ) : ℝ :=
  ((9-8*x)/3 * y*z + (1+8*x)/3*(1-y)*(1-z))/2

theorem coefficients (x : ℝ) (lo : 0 ≤ x) (hi : x ≤ 1) :
    1 ≤ (9-8*x)/3 * ((1+8*x)/3) := by
  nlinarith [mul_nonneg lo (sub_nonneg.mpr hi)]

theorem residual (x y z : ℝ) :
    1-x-y-z+x*y+y*z+z*x+charge x y z+charge y z x+charge z x y = 3/2 := by
  unfold charge
  ring

theorem mixed (x L C : ℝ) (lo : 1/3 ≤ x) (hi : x ≤ 1/2)
    (hL : 3 ≤ L) (h : L*(3*x-4*x^2)+x < C) : L < 2*C-1 := by
  have f : 0 ≤ 3*x-4*x^2-1/2 := by
    nlinarith [mul_nonneg (sub_nonneg.mpr lo) (sub_nonneg.mpr hi)]
  have g : 0 ≤ (L-3)*(3*x-4*x^2-1/2) := mul_nonneg (sub_nonneg.mpr hL) f
  nlinarith [mul_nonneg (sub_nonneg.mpr lo) (sub_nonneg.mpr hi)]

end ThreeParticle
