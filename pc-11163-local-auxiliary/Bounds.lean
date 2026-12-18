import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace Activation

-- Scalar pieces only, over the rationals.
theorem unused (cap mass : ℚ) (h : cap*mass ≤ 1) :
    0 ≤ 1-cap*mass := by linarith

theorem combine (p q r : ℚ) (h : q*r=p) :
    q*(1-r)+(1-q)=1-p := by linarith

theorem scalarMixture (v c g b : ℚ) (hv : v ≤ 1) (hb : -6 ≤ b)
    (he : c = v*g+(1-v)*b) : (g+6)*v-6 ≤ c := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hv) (sub_nonneg.mpr hb)]

theorem margin (g w : ℚ) (hg : 0 < g) (hu : g ≤ 2)
    (hw : 1-g/16 ≤ w) : g/2 ≤ (g+6)*w-6 := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hw) (show 0 ≤ g+6 by linarith),
    mul_nonneg hg.le (sub_nonneg.mpr hu)]

theorem verifiedExample :
    let u : ℚ := 7/10
    let p : ℚ := 49/50
    let q : ℚ := 99/100
    let z := 1-p*u/3
    let x := p*(1+u)/3
    2*u^2 < 1 ∧ 2*x^2 > z^2 ∧
    4*q*(1-q)^3*z/16 = 38181/200000000000 := by
  dsimp
  norm_num

end Activation
