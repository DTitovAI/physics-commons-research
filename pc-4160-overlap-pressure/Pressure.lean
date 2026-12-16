import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp

/- Algebraic sublemmas only, with all probabilistic inputs explicit. -/
namespace Pressure

theorem gg_rearrange (r m f old next : ℝ)
    (h : (1 - m)*f = f + old - r*next) :
    r*next = m*f + old := by linarith

theorem pressure_plus (c d : ℝ) :
    (1+d)^2*c - c - 2*c*d = c*d^2 := by ring

theorem pressure_minus (c d : ℝ) :
    (1-d)^2*c - c + 2*c*d = c*d^2 := by ring

theorem new_child (s k a b : ℝ) (h : 0 < s-a) :
    1 - (s-k*b)/(s-a) = (k*b-a)/(s-a) := by
  have hne : s-a ≠ 0 := ne_of_gt h
  field_simp
  ring

theorem join_path (n s t a b : ℝ) (h : 0 < s-a) (hn : 0 < n) :
    ((s-a)/n)*((t-b)/(s-a)) = (t-b)/n := by
  have hne : s-a ≠ 0 := ne_of_gt h
  have hn' : n ≠ 0 := ne_of_gt hn
  field_simp

theorem bounded_shift (x y m h : ℝ) (hm : 0 < m)
    (hb : x-y ≤ h) : x/m - y/m ≤ h/m := by
  rw [← sub_div]
  exact div_le_div_of_nonneg_right hb hm.le

theorem defect (x y : ℝ) :
    2*((x^2+y^2)/2) - (((x+y)/2)^2 + (x^2+y^2)/2) =
    (x-y)^2/4 := by ring
end Pressure
