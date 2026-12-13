import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.LinearCombination

/- Selected identities and absorptions for the rotor estimate. -/
namespace Drift

theorem sixth_slope (x y s : ℝ) :
    6*x*(s^2+x^2)^2 - 6*y*(s^2+y^2)^2 =
      6*(x-y)*(s^4+2*s^2*(x^2+x*y+y^2)+x^4+x^3*y+x^2*y^2+x*y^3+y^4) := by
  ring

/-- Real and imaginary relations for a multiplier whose product with
    exp(i*d)-1 is i*d*exp(i*d). -/
theorem drift_cancellation (a b c d x y w : ℝ)
    (hr : a*(c-1)-b*d = -w*d)
    (hi : b*(c-1)+a*d = w*c) :
    (a*(x*c-y*d)-b*(y*c+x*d))-(a*x-b*y) = -w*(y*c+x*d) := by
  linear_combination x*hr - y*hi

theorem first_impulse (I J t r x y s u : ℝ)
    (ht : I*r = t*(x-y)) (hs : s = (x-y)*u) :
    I*J*u*r-t*J*s = 0 := by
  rw [hs]
  linear_combination J*u*ht

theorem stop_sum (X : ℕ → ℝ) (c : ℝ)
    (h : ∀ n, X (n+1) ≤ X n + c) (n : ℕ) :
    X n ≤ X 0 + n*c := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [Nat.cast_succ]
    linarith [h n]

theorem relative_entropy_tilt (v h C : ℝ)
    (hv : 0 ≤ v) (hc : 0 < C)
    (bound : ∀ r : ℝ, 0 < r → r*v ≤ h+C*r^2) (hh : 0 ≤ h) :
    v^2 ≤ 4*C*h := by
  rcases hv.eq_or_lt with e|hv'
  · rw [← e]
    nlinarith [mul_nonneg hc.le hh]
  · have ht := bound (v/(2*C)) (div_pos hv' (by linarith))
    field_simp at ht
    nlinarith

theorem endpoint (h a r x : ℝ) (hx : x^2 = h) (hh : h ≤ a*x+r) :
    h ≤ a^2+2*r := by
  nlinarith [sq_nonneg (x-a)]

theorem close_energy (h E a b c : ℝ) (hh : 0 ≤ h) (hb : 0 ≤ b)
    (he : E ≤ a+c*h) (hr : h ≤ b*E) (hbc : b*c ≤ 1/2) :
    h ≤ 2*b*a := by
  nlinarith [mul_le_mul_of_nonneg_left he hb, mul_le_mul_of_nonneg_right hbc hh]

end Drift
