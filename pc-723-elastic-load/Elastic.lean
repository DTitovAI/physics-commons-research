import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp

/- Auxiliary algebra. Analytic results are in proof.md. -/
namespace ElasticLoad

theorem det_increment (a b c d : ℝ) :
    (1+a)*(1+d)-b*c-1 = a+d+(a*d-b*c) := by ring

theorem scalar_background (a b c : ℝ) :
    a^2+b^2+c^2+(-a)^2 - 2*(a*(-a)-b*c) =
    2*(a^2+(-a)^2+2*((b+c)/2)^2) := by ring

theorem projected_gap (x y L M : ℝ) (h : 0 ≤ x) (hyp : L*x ≤ y)
    (hM : 0 ≤ M) : L*x ≤ y+M*x := by
  nlinarith [mul_nonneg hM h]

theorem inverse_step (h d z : ℝ) (hp : h ≤ z+d) (hd : d ≤ h/2) :
    h ≤ 2*z := by linarith

theorem shear_leading (x e : ℝ) :
    1 - (1 - x*(1-e)) = x*(1-e) := by ring

theorem shear_second (x e : ℝ) (h : 0 < x) :
    1/(1+x) - (1-x*(1-e)) = x^2/(1+x) - x*e := by
  have hp : 0 < 1+x := by linarith
  field_simp
  ring

theorem shear_error_positive (x e : ℝ) (h : 0 < x) (he : e*(1+x) < x) :
    0 < x^2/(1+x) - x*e := by
  have hp : 0 < 1+x := by linarith
  have ht : x*e*(1+x) < x^2 := by nlinarith [mul_lt_mul_of_pos_left he h]
  exact sub_pos.mpr ((lt_div_iff₀ hp).mpr ht)

end ElasticLoad
