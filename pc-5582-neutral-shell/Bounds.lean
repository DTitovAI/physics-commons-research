import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace Shell

-- Algebra after computing the two-copy CAR contractions.
theorem retained_energy (t w g tx wx x s : ℝ)
    (ht : 0 ≤ t) (hg : 0 ≤ g) (hw : -g ≤ w)
    (he : wx ≤ 0) (hx : 0 ≤ x) (hs : 0 ≤ s) (hu : s ≤ 1) :
    (1-s)*t + (1-s)^2*w + s*tx + s^2*wx - s*(1-s)*x ≤
      t+w+2*s*g+s*tx := by
  have ha : 0 ≤ s*(2-s) := mul_nonneg hs (by linarith)
  have hb := mul_nonneg ha (sub_nonneg.mpr hw)
  have hc := mul_nonpos_of_nonneg_of_nonpos (sq_nonneg s) he
  have hd := mul_nonneg (mul_nonneg hs (sub_nonneg.mpr hu)) hx
  nlinarith only [hb, hc, hd, mul_nonneg hs ht, mul_nonneg (sq_nonneg s) hg]

theorem residual (a z s : ℝ) (h : 0 ≤ a) (hz : z ≤ a)
    (hs : 0 ≤ s) (ht : s ≤ 1) (hr : a-z ≤ s*a/4) :
    (s*a/2 ≤ z-(1-s)*a ∧ z-(1-s)*a ≤ 2*s*a) ∧
    (s*a/2 ≤ a-(1-s)*z ∧ a-(1-s)*z ≤ 2*s*a) := by
  have hp := mul_nonneg hs h
  have hu := mul_nonneg (sub_nonneg.mpr ht) (sub_nonneg.mpr hz)
  have hv := mul_nonneg hs (sub_nonneg.mpr hz)
  constructor <;> constructor <;> linarith

theorem young4 (x y : ℝ) : 4*x*y^3 ≤ x^4+3*y^4 := by
  nlinarith only [mul_nonneg (sq_nonneg (x-y))
    (add_nonneg (sq_nonneg (x+y)) (mul_nonneg (show (0:ℝ) ≤ 2 by norm_num) (sq_nonneg y)))]

theorem neutral (l h b : ℝ)
    (hvol : b*((l+2*h)^3-(l+h)^3)=(l+3*h)^3-l^3) :
    -((l+h)^3-l^3)+(b-1)*((l+2*h)^3-(l+h)^3)-((l+3*h)^3-(l+2*h)^3)=0 := by
  linarith

end Shell
