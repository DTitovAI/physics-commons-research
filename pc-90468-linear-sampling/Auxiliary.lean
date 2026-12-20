import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace LinearSampling

theorem adjacent (a b c d e f : ℝ) :
   (a*d-b*c) - (a*f-b*e) + (c*f-d*e)
   = (a-c)*(d-f)-(b-d)*(c-e) := by ring

theorem half (x y : ℝ) : (x+y)^2 ≤ 2*(x^2+y^2) := by
  nlinarith [sq_nonneg (x-y)]

theorem interpolation (x y h L E : ℝ)
    (hh : 0 < h) (hxy : L ≤ x + y) (hL : 0 ≤ L)
    (margin : E + E < h * L^2) :
    -h*(x^2+y^2) + E < 0 := by
  have p : 0 ≤ (x+y-L)*(x+y+L) :=
    mul_nonneg (by linarith) (by linarith)
  have lower : L^2 ≤ 2*(x^2+y^2) := by nlinarith [half x y]
  nlinarith [mul_le_mul_of_nonneg_left lower hh.le]

theorem slice (x y q t : ℝ) (hx : 0 < x) (hy : 0 < y)
    (hq : q ≤ 0) (ht : 0 ≤ t) (hu : t ≤ 1) :
    0 < (1-t)*x + t*y - t*(1-t)*q := by
  have h : 0 ≤ t*(1-t) := mul_nonneg ht (by linarith)
  have v := mul_nonpos_of_nonneg_of_nonpos h hq
  rcases lt_or_eq_of_le ht with e | e
  · linarith [mul_pos e hy, mul_nonneg (sub_nonneg.mpr hu) hx.le]
  · subst t
    linarith
end LinearSampling
