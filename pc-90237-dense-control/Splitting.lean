import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

/- Algebraic substeps of Sections 2 and 4 only. -/
namespace DenseControl

theorem mixed (a b q r : ℝ)
    (h : a - b = q - r) (j : a + b = r + q) :
    a = q ∧ b = r := by constructor <;> linarith

theorem cyclic_fraction (g t : ℝ) (ne : g ^ 2 - t ^ 2 ≠ 0) (p : 0 < g + t) :
    g / (g^2 - t^2) = t / (g^2 - t^2) + 1 / (g+t) := by
  have h : (g - t) * (g + t) = g^2 - t^2 := by ring
  have aux : (g - t) / (g^2 - t^2) = 1 / (g+t) := by
    apply (div_eq_div_iff ne p.ne').2
    rw [h, one_mul]
  rw [← aux, ← add_div]
  ring

theorem skew (A B : ℝ) : -A + (A+B)/2 = (B-A)/2 := by ring
theorem order2 (t a b c : ℝ) :
    t^2 * a + t^3 * b + t^2 * (c - a) = t^2 * (c + t*b) := by ring
theorem symmetric_diag (a b x : ℝ) (h : a * x = b * x) (hx : x ≠ 0) :
    a = b := mul_right_cancel₀ hx h

theorem length_bound (k : ℕ) :
    6 * (2 * k + 1) = 12 * (k + 2) - 18 := by omega

theorem strict_gain (n : ℤ) (hn : 20 ≤ n) :
    2 * (12*n - 18) < n * (n + 3) - 4 := by
  have h2 : 0 ≤ n-20 := by omega
  nlinarith

end DenseControl
