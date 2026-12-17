import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Convert
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp

/- Algebra for the curvature sign test and its positive tail. -/
namespace WiltonCheck
theorem curveSign (x y b : ℝ) :
    (2*x*(2*y)/(1+y^2)*(1+4*b*x^2)-4*x*y*(1+b*x^2))*(1+y^2)
      = 4*x*y*(b*x^2*(3-y^2)-y^2) := by
  have hp : 0 < 1+y^2 := by positivity
  field_simp
  ring

theorem curvature (x y : ℝ) (h : x ≠ 0) :
    2*(3*x*y)*((6:ℝ)*y^3/x+2*(1-y^2)*(3+2*y^2-3*x*y)) -
      (y*(3+2*y^2)+3*x*(1-y^2))^2 =
    -9*y^2 + 24*y^4 - 4*y^6 + 6*x*y*(1-y^2)*(3+2*y^2) -
    9*x^2*(1-y^2)*(1+3*y^2) := by
  field_simp
  ring

def P (m : ℤ) := 36*m^2-78*m+42
def Q (m : ℤ) := 144*m^2-120*m+75
def C (m : ℕ) : ℤ := 11*9^m-4^m*P m-Q m
theorem initial :
    C 1 = 0 ∧ C 2 = 0 ∧ C 3 = -1440 ∧ C 4 = -8064 ∧ C 5 = 81216 := by
  decide
theorem positive_tail (n : ℕ) : C (n+5) > 0 := by
  induction n with
  | zero => decide
  | succ n ih =>
    have hp : 0 < 9 * P (↑n+5) - 4 * P (↑n+5+1) := by
      convert (show (0:ℤ) < 180 * (n:ℤ)^2 + 1122*n + 1488 by positivity) using 1
      unfold P
      ring
    have hq : 0 < 9 * Q (↑n+5) - Q (↑n+5+1) := by
      convert (show (0:ℤ) < 1152 * (n:ℤ)^2 + 10272*n + 23136 by positivity) using 1
      unfold Q
      ring
    have h : C (n+1+5) = 9 * C (n+5) +
        4^(n+5)*(9*P (↑n+5)-4*P (↑n+5+1)) + (9*Q (↑n+5)-Q (↑n+5+1)) := by
      rw [show n+1+5=n+5+1 by omega]
      unfold C
      rw [pow_succ, pow_succ (4:ℤ)]
      push_cast
      ring
    change 0 < C (n+1+5)
    rw [h]
    positivity
end WiltonCheck
