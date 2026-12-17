import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace Prefix

theorem branch (p r e : ℝ) (hr : 0 < r) (hp : r ≤ p) (hu : p ≤ 1)
    (he : p^3 * (1-p) ≤ e) (hsmall : 4*e ≤ r^3) :
    3/4 ≤ p := by
  have hc := pow_le_pow_left₀ hr.le hp 3
  have h := mul_le_mul_of_nonneg_right hc (sub_nonneg.mpr hu)
  apply le_of_mul_le_mul_left _ (pow_pos hr 3)
  nlinarith only [he,h,hsmall]

theorem square_absorption (v x s k q : ℝ)
    (hv : x^2 = v + s^2) (hs : s^2 ≤ 2*k^2 + 2*q*x^2) (hq : q ≤ 1/4) :
    x^2 ≤ 2*v + 4*k^2 := by
  nlinarith only [hv,hs,mul_le_mul_of_nonneg_right hq (sq_nonneg x)]

theorem finish (x b : ℝ) (hb : 1 ≤ b)
    (h : x^2 ≤ b*(1+x)) : x ≤ 2*b := by
  by_contra! hh
  nlinarith [mul_pos (show 0 < x-b by linarith) (show 0 < x-1 by linarith)]

-- Four scalar magnitude regimes in (10), by exchanging the factors if necessary.
theorem bothClipped (x y t : ℝ) :
    2*(x*y - t*t) ≤ x^2-t^2 + (y^2-t^2) := by
  nlinarith [sq_nonneg (x-y)]

theorem oneClipped (x y t : ℝ) (hx : t ≤ x) (hy : y ≤ t) :
    2*(x*y-t*y) ≤ x^2-t^2 := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hx) (sub_nonneg.mpr hy),sq_nonneg (x-t)]

end Prefix
