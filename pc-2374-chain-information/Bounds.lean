import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Positivity

-- Only scalar consequences of the operational identities.
namespace ChainInformation

theorem square_obstruction (ab x y parity rest : ℝ)
    (xok : 1 ≤ x) (yok : 1 ≤ y) (lower : x + y ≤ ab)
    (hidden : parity = 0) (upper : ab ≤ parity + rest)
    (bit : rest ≤ 1) : False := by
  linarith

theorem affine_midpoint_impossible (a b c s : ℝ)
    (first : b - a = s) (second : c - b = s) (strict : a + c < 2*b) :
    False := by
  linarith

-- Two points in an overlap with different ratios of the defining slacks.
theorem forced_incidence (f g f' g' a b : ℝ)
    (line : a*g = b*f) (line' : a*g' = b*f')
    (det : f*g' - f'*g ≠ 0) : a = 0 ∧ b = 0 := by
  have h : a*(f*g' - f'*g) = 0 := by
    linear_combination f * line' - f' * line
  have k : b*(f*g' - f'*g) = 0 := by
    linear_combination g * line' - g' * line
  exact ⟨(mul_eq_zero.mp h).resolve_right det,
         (mul_eq_zero.mp k).resolve_right det⟩

theorem flag_cap (m v pad mix credit left right H : ℝ)
    (hm : 1 ≤ m) (hp : 0 ≤ pad) (hl : 0 ≤ left) (hr : 0 ≤ right)
    (hc : credit ≤ H)
    (identity : m*mix - (v+(m-1)*pad) = m*(left+right-credit)) :
    v ≤ m*(mix+H) := by
  have hn : 0 ≤ m := by linarith
  nlinarith [mul_nonneg (sub_nonneg.mpr hm) hp,
             mul_nonneg hn (show 0 ≤ left+right+H-credit by linarith)]

end ChainInformation
