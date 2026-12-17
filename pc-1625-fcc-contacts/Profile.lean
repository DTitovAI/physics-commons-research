import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity

/- Auxiliary side-ball exclusion on every sloping interval, in integer coordinates. -/
namespace FCCProfile

def Safe (a b u v : ℝ) : Prop :=
  ∀ t : ℝ, 0 ≤ t → t ≤ 1 →
  200000000 ≤ (20000 - ((1-t)*a + t*b))^2 + ((1-t)*u + t*v)^2

theorem safe_of_coeff (a b u v : ℝ)
    (left : 200000000 ≤ (20000-a)^2 + u^2)
    (middle : 200000000 ≤ (20000-a)*(20000-b) + u*v)
    (right : 200000000 ≤ (20000-b)^2 + v^2) : Safe a b u v := by
  intro t ht ht'
  have h : 0 ≤ 1-t := by linarith
  have e : (20000 - ((1-t)*a + t*b))^2 + ((1-t)*u + t*v)^2 =
      (1-t)^2*((20000-a)^2 + u^2) + (2*t*(1-t))*((20000-a)*(20000-b)+u*v)
      + t^2*((20000-b)^2+v^2) := by ring
  rw [e]
  linarith [mul_le_mul_of_nonneg_left left (sq_nonneg (1-t)),
    mul_le_mul_of_nonneg_left middle (show 0 ≤ 2*t*(1-t) by positivity),
    mul_le_mul_of_nonneg_left right (sq_nonneg t)]

theorem piece1 : Safe 1600 1900 0 492 := by
  apply safe_of_coeff <;> norm_num

theorem piece2 : Safe 1900 2200 492 943 := by
  apply safe_of_coeff <;> norm_num

theorem piece3 : Safe 2200 2600 943 1505 := by
  apply safe_of_coeff <;> norm_num

theorem piece4 : Safe 2600 3100 1505 2167 := by
  apply safe_of_coeff <;> norm_num

theorem piece5 : Safe 3100 3700 2167 2922 := by
  apply safe_of_coeff <;> norm_num

theorem piece6 : Safe 3700 4400 2922 3769 := by
  apply safe_of_coeff <;> norm_num

theorem piece7 : Safe 4400 5200 3769 4707 := by
  apply safe_of_coeff <;> norm_num

theorem piece8 : Safe 5200 6100 4707 5737 := by
  apply safe_of_coeff <;> norm_num

theorem piece9 : Safe 6100 7100 5737 6859 := by
  apply safe_of_coeff <;> norm_num

theorem piece10 : Safe 7100 8200 6859 8074 := by
  apply safe_of_coeff <;> norm_num

theorem piece11 : Safe 8200 9100 8074 9057 := by
  apply safe_of_coeff <;> norm_num

theorem piece12 : Safe 9100 9600 9057 9600 := by
  apply safe_of_coeff <;> norm_num

theorem piece13 : Safe 9600 10000 9600 10000 := by
  apply safe_of_coeff <;> norm_num

theorem flux_gap (volume perimeter tail : ℝ)
    (flux : 6 * volume ≤ 2 * perimeter + tail)
    (gain : perimeter < 3 * volume - 6914 / 1000000) :
    13828 / 1000000 < tail := by linarith

end FCCProfile
