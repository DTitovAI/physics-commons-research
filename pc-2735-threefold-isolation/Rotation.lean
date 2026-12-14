import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace Threefold

theorem diagonal (M z p a Q J u W : ℝ)
    (h : W = (p-a*M)*z + u) :
    -u-p*z-a*J + a*Q + a*(J+z*M-Q) = -W := by
  rw [h]
  ring

theorem smaller_branch (x y q b δ : ℝ) 
    (h : δ ≤ x + b*(y-q)) (g : δ ≤ x - b*(y-q)) :
    δ ≤ x - b*|y-q| := by
  rcases le_total 0 (y-q) with hc | hc
  · rwa [abs_of_nonneg hc]
  · rw [abs_of_nonpos hc]
    linarith

theorem outward (s t a b m : ℝ) (h1 : s ≤ t) (h2 : t < m)
    (h3 : a + m ≤ b) : s + a - b < 0 := by
  linarith

theorem separated (x y W w J m : ℝ) (hx : 0 < x)
    (hW : 0 < W) (hm : 0 < m)
    (he : J + m ≤ W*w) (h : W*y ≤ J*x) : y < w*x := by
  have ht : J < W*w := by linarith
  have hh := mul_lt_mul_of_pos_right ht hx
  apply lt_of_mul_lt_mul_left _ hW.le
  nlinarith

theorem quotient (r k A C : ℝ) (hk : k < 1) (h : r ≤ k*r + A)
    (hb : A ≤ (1-k)*C) : r ≤ C := by
  apply le_of_mul_le_mul_left _ (sub_pos.mpr hk)
  linarith

theorem tail_gap (L : ℝ) (h : 0 ≤ L) :
    0.33 + 0.042*L < 0.98 * (0.070*(10.4+0.82*(4+L))) := by
  linarith

theorem ratio_at_tip (x z A C : ℝ) (hz : 0 ≤ z) (hx : 0 < x)
    (hc : 0 ≤ C)
    (h : |x^2-z^2| * A ≤ C*(x^2+z^2)) :
    |x-z| * A ≤ C*(x+z) := by
  apply le_of_mul_le_mul_left _ (add_pos_of_pos_of_nonneg hx hz)
  rw [show (x+z) * (|x-z| * A) = |x^2-z^2| * A by
    rw [sq_sub_sq, abs_mul, abs_of_pos (add_pos_of_pos_of_nonneg hx hz)]
    ring]
  nlinarith [mul_nonneg hc (mul_nonneg hx.le hz)]

end Threefold
