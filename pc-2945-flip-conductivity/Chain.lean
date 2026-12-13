import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith

/- Local algebra behind the current test and the two scalar bounds. -/
namespace AnharmonicChain

theorem cancel_curvature (K R p q : ℝ) (h : K*R = 1) :
    -K*(q*(q*R) - p*(p*R)) = p^2-q^2 := by
  calc
    _ = K*R*(p^2-q^2) := by ring
    _ = _ := by rw [h]; ring

theorem weighted_residual (x y z a : ℝ) (h : z+x = (2-a)*y) :
    (z-y)-(y-x) = -a*y := by linarith

theorem trial_gap (B H G c g : ℝ) (hg : g ≠ 0) :
    16*g^3*(B/(2*g) - (c/g-H/(2*g)-G/(16*g^3))) =
    8*g^2*(B-2*c+H)+G := by
  field_simp
  ring

theorem upper_response (c b z : ℝ) (hz : 0 < z)
    (h : c*z^2 ≤ b*z*(1-z)) :
    (c+b)*z ≤ b := by
  apply le_of_mul_le_mul_right _ hz
  nlinarith

theorem lower_response (B b z : ℝ) (hz : z < 1)
    (h : b*(1-z)^2 ≤ B*z*(1-z)) :
    b ≤ (b+B)*z := by
  apply le_of_mul_le_mul_right _ (sub_pos.mpr hz)
  nlinarith

theorem correction (d : ℝ) (hd : 0 < d) (hu : d < 1) :
    3*d*(2-d) + 3*d^2/2 = 6*d - 3*d^2/2 ∧ 0 < 6*d - 3*d^2/2 := by
  constructor
  · ring
  · nlinarith [mul_pos hd (sub_pos.mpr hu)]
end AnharmonicChain
