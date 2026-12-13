import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

namespace GridResonance

theorem linearization (a b c : ℝ) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) :
    Real.log (((2*b+a)/3) / ((2*c+b)/3)) =
    Real.log (b/c) + Real.log ((2+a/b)/3) - Real.log ((2+b/c)/3) := by
  have hi : ((2*b+a)/3) / ((2*c+b)/3) =
      (b/c) * ((2+a/b)/3) / ((2+b/c)/3) := by
    field_simp
  rw [hi, Real.log_div (by positivity) (by positivity),
      Real.log_mul (by positivity) (by positivity)]

theorem speed_family (x : ℝ) (hx : 1 < x) :
    (2 + (2/(x*(x+1)))*x^3) / (2 + 2/(x*(x+1))) = x := by
  have h : 0 < x := by linarith
  field_simp
  ring

theorem exact_kernel (x : ℝ) (hx : 0 < x) :
    ((1+64*x)*(1+x/64))/(1+x)^2 =
    1 + (3969/64)*x/(1+x)^2 := by
  field_simp
  ring

theorem mass_ray (prev next p speed : ℝ)
    (h : next = prev - p + speed*p) :
    prev - next = (1-speed)*p := by linarith

theorem moving_contact (v w u p G H b s : ℝ) (h : s < b) :
    (1-b)*v+b*w + (p-u) + (u+H-G)/(b-s) =
    (1-b)*(v+u/(b-s)) + b*(w+p/(b-s)) -
      ((G-s*u)-(H-s*p))/(b-s) := by
  have hb : 0 < b-s := by linarith
  field_simp
  ring

theorem two_cell_defect (a m : ℝ) :
    ((m+a)^2+(m-a)^2)/2 - ((m+a+(m-a))/2)^2 = a^2 := by ring

theorem mesh_obstruction (c err tr l r : ℝ) (hc : 0 < c) (hl : l ≤ c/5)
    (hr : r ≤ c/5) (ht : tr ≤ c/5) (lower : c-err ≤ l+tr+r) :
    0 < err := by linarith

theorem hold_factor (p : ℝ) (k : ℕ) :
    (1-p) * (1-2*p)^k - p * (1-2*p)^k = (1-2*p)^(k+1) := by
  rw [pow_succ]
  ring

end GridResonance
