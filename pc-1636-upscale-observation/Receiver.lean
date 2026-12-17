import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

namespace Receiver

theorem responses (a b r : ℝ) :
    a^2 + b^2 + 2*a*b*r = (a-b)^2 + 2*a*b*(1+r) := by ring

theorem finite_window (B C q : ℝ) (hB : 0 ≤ B)
    (hC : 0 ≤ C) (hle : q ≤ 1)
    (e : -q*B ≤ C-B) (f : C-B ≤ q*B) :
    (1-q)^2*B^2 ≤ C^2 ∧ C^2 ≤ (1+q)^2*B^2 := by
  have lo : 0 ≤ (1-q)*B := mul_nonneg (by linarith) hB
  have h1 : (1-q)*B ≤ C := by linarith
  have h2 : C ≤ (1+q)*B := by linarith
  have l := mul_self_le_mul_self lo h1
  have u := mul_self_le_mul_self hC h2
  constructor <;> nlinarith

theorem forced_balance (eps k U V a c : ℝ)
    (h : eps*a = k*U*V*c/2) :
    -k*U*V*c/2 + eps*a = 0 := by linarith

theorem work_fraction (I y k : ℝ) (h : I = y/8 + 3/4 + k^2/4) :
    (y/8)*(6+2*k^2+y) = I*y := by rw [h]; ring

theorem signed_work (W X f Q V : ℝ)
    (h : f*W = Q-X) (i : Q = -V) : f*W = -(V+X) := by linarith

theorem product_error (a b E U : ℝ)
    (h : |a-b| ≤ E) (u : |a+b| ≤ U) :
    |a^2-b^2| ≤ E*U := by
  rw [show a^2-b^2=(a-b)*(a+b) by ring, abs_mul]
  exact mul_le_mul h u (abs_nonneg _) (le_trans (abs_nonneg _) h)

end Receiver
