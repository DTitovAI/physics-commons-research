import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/- Scalar identities and exponent tests, not a formalization of the SPDE. -/
namespace ThermalCutoff

theorem conjugated_terms (d x f g v : ℝ) :
    d*(v - 2*x*g + (x^2-1)) + (d*x-f)*(g-x) + d - x*f
    = d*v+(-d*x-f)*g := by ring

theorem energy_absorption (e b y m : ℝ)
    (h : e ≤ b + e/4 + e/4 + y + 4*m) (hm : 4*m ≤ e/4 + b) :
    e ≤ 8*b + 4*y := by linarith

theorem competing_powers (x : ℝ) (hl : 3/4 < x) :
    0 < 5*x-15/4 ∧ 3*x-11/4 < 5*x-15/4 ∧ 7/8-2*x < 0 := by
  constructor
  · linarith
  constructor <;> linarith

theorem storage (x : ℝ) :
    3*x-11/4 < 0 ↔ x < 11/12 := by constructor <;> intro h <;> linarith

theorem kolmogorov (x : ℝ) (hl : 3/4 < x) :
    3*x + 2*(3/4)*(1/3) > 11/4 ∧ (3/2)*(11/4-3*x) < 3/4 := by
  constructor <;> linarith

theorem increment_floor (r k L : ℝ) (hr : 0 ≤ r) (hk : 0 ≤ k)
    (hL : k ≤ L) (ht : L*r ≤ 1) : (k*r)^2 ≤ 1 := by
  have h := le_trans (mul_le_mul_of_nonneg_right hL hr) ht
  nlinarith [mul_nonneg hk hr]

theorem resolved_power :
    2*(1+(1:ℝ)/3)/(1-1/3)=4 := by norm_num

theorem low_reference (p d i m s : ℝ) :
    p*(d^2*i+2*d*(-m)+s)+p*(d-1)*s =
      p*d*(d*i-2*m+s) := by ring

theorem work_on_low (a b u v w z : ℝ) :
    (a-b-w-z*a) - ((a+u)-(b+v)-w) - v - z*b
      = -u - z*a - z*b := by ring

theorem high_cross_terms (a b c x y : ℝ) :
    a*x^2+2*b*x*y+c*y^2-a*x^2 = y*(c*y+2*b*x) := by ring

theorem stress_error_exponent (x : ℝ) (h : x < 1) :
    3*x - 11/4 - 1/4 < 0 := by linarith

end ThermalCutoff
