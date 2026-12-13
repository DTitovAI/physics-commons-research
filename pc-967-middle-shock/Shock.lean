import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

namespace MiddleShock

theorem axis_gap (x : ℝ) : 1 / 2 ≤ (1 - x)^2 + x^2 := by
  nlinarith [sq_nonneg (x - 1 / 2)]

theorem outer_block_det (a b s : ℝ) :
    (4 * (b^2 - a^2) - s) * (4 * (a^2 - b^2) - s) - (8 * a * b)^2 =
    s^2 - 16 * (a^2 + b^2)^2 := by ring

theorem divided_invertible (d2 s : ℝ) (hd : 1 / 2 ≤ d2)
    (hs : s^2 ≤ 1) : s^2 - 16 * d2^2 ≤ -3 := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hd) (show 0 ≤ d2 + 1 / 2 by linarith)]

theorem endpoint_entropy (h : ℝ) :
    ((-1 : ℝ) / 2 + (-h) * (-4*h+h^2/2) - (-1/6+2*h^2-h^3/6)) -
    (1/2 + h * (-4*h+h^2/2) - (1/6-2*h^2+h^3/6)) =
    -2/3 + 4*h^2 - 2*h^3/3 := by ring

theorem dissipation (h : ℝ) (h1 : -1 / 4 ≤ h) (h2 : h ≤ 1 / 4) :
    -2/3 + 4*h^2 - 2*h^3/3 < 0 := by
  nlinarith [mul_nonneg (sub_nonneg.mpr h2) (sub_nonneg.mpr h1),
             mul_nonneg (sub_nonneg.mpr h1) (sq_nonneg h)]

theorem strict_lax (v s l : ℝ) (hv : v < 1)
    (h1 : (1-v)/4 ≤ 1-s) (h2 : 1-s ≤ 2*(1-v)/3)
    (h3 : 3*(1-v)/4 ≤ 1-l) : l < s ∧ s < 1 := by
  constructor <;> linarith

theorem characteristic_separation (g gp t u b c : ℝ)
    (hu : u ≤ t) (ht : t ≤ 1) (hg : g ≤ b)
    (hp : -(1-u)*gp ≤ c) (hc : 0 ≤ c) (hsmall : b+c < 4) :
    0 < 4-g+(t-u)*gp := by
  rcases le_total 0 gp with hl | hr
  · linarith [mul_nonneg (sub_nonneg.mpr hu) hl]
  · linarith [mul_nonpos_of_nonneg_of_nonpos (sub_nonneg.mpr ht) hr]

theorem curved_wave (y : ℝ) :
    12*y^2+3*y^3 = (4+y)*(3*y^2) := by ring

theorem matching (h : ℝ) (hh : 0 < h) : 0 < 2*(3*(-h)^2) := by
  nlinarith [sq_pos_of_pos hh]

end MiddleShock
