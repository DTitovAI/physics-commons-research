import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/- Auxiliary identities for the support path and the admission tests. -/
namespace TriangleCharts
theorem level (a b c d s t : ℝ) (h : a + b*s + c*t + d*s*t = 0) :
    (d*s+c)*(d*t+b) = b*c-a*d := by
  nlinarith [congrArg (fun z : ℝ => d*z) h]

theorem critical_count (above below : ℤ) :
    (above - below) + (above + below) = 2*above := by ring

theorem test_regime (z C F : ℝ) (zpos : 0 < z)
    (h : C*z < 1) (hmin : F ≤ C*z^2) : F < z := by
  nlinarith [mul_lt_mul_of_pos_left h zpos]

theorem separation (h c tD mu Z : ℝ) (hh : 0 ≤ h)
    (h0 : tD/2 ≤ c) (hr : c ≤ h*mu) (hz : mu ≤ Z) :
    tD ≤ 2*h*Z := by
  nlinarith [mul_le_mul_of_nonneg_left hz hh]

theorem scale_to_polynomial (h tD Z scaleD RD : ℝ)
    (hs : 0 ≤ scaleD) (hmu : tD ≤ 2*h*Z)
    (heq : scaleD*tD = RD) :
    RD ≤ 2*h*scaleD*Z := by
  nlinarith [mul_le_mul_of_nonneg_left hmu hs]
end TriangleCharts
