import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

namespace Stress

theorem trace_cap (Y A B J : ℝ) (ha : 0 ≤ A)
    (h : Y^2 ≤ A*B) (g : A+B ≤ J) : Y^2 ≤ A*(J-A) := by
  exact le_trans h (mul_le_mul_of_nonneg_left (by linarith) ha)

theorem discriminant (Y A J : ℝ) (h : Y^2 ≤ A*(J-A)) :
    4*Y^2 ≤ J^2 := by nlinarith [sq_nonneg (J-2*A)]

theorem transverse_lower (Y A J a : ℝ)
    (h : Y^2 ≤ A*(J-A)) (small : 2*a ≤ J)
    (gap : a*(J-a) < Y^2) : a < A := by
  by_contra hn
  have hh : 0 ≤ a - A := by linarith
  have hh' : 0 ≤ J - a - A := by linarith
  nlinarith [mul_nonneg hh hh']

theorem shear_test (P Y A J M K x z nu power c : ℝ)
    (k : 0 < K) (v : 0 < nu) (hz : 0 ≤ z)
    (h : Y^2 ≤ A*(J-A)) (stress : A ≤ 2*M+2*K*x)
    (balance : nu*x^2 = P+power) (target : nu*z^2 = (1+c)*P)
    (small : 2*(2*M+2*K*z) ≤ J)
    (gap : (2*M+2*K*z)*(J-(2*M+2*K*z)) < Y^2) :
    c*P < power := by
  have lt := transverse_lower Y A J _ h small gap
  have hzx : z < x := by
    by_contra bad
    have le : x ≤ z := by linarith
    linarith [mul_le_mul_of_nonneg_left le k.le]
  have hsq : z^2 < x^2 := by nlinarith
  have hh := mul_lt_mul_of_pos_left hsq v
  linarith

theorem shear_cap (K cost W power V : ℝ)
    (h : 2*V ≤ K*cost) (balance : cost=W-power) :
    K*power ≤ K*W-2*V := by rw [balance] at h; linarith

end Stress
