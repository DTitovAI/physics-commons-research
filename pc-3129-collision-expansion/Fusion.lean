import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/- Supplementary scalar calculations, not the operator or regularity theory. -/
namespace Fusion

theorem critical_power (d xi : ℝ) :
    (d-(2-xi))+(2-xi) = d := by ring

theorem annular_balance (d xi j : ℝ) :
    (2-xi)-d-(j-1)*(d-(2-xi)) = -j*(d-(2-xi)) := by ring

theorem duality (u b : ℝ) :
    (-b-u)*(-b-u+b) = u*(u+b) := by ring

theorem ell_two (d xi : ℝ) (h : 0 < xi) :
    (d-1)*2*(2+(d-2+xi)) < (d-1+xi)*2*(2+d-2) := by
  linarith

theorem pair_polynomial (u g d j : ℝ) :
    (u+g*j)*(u+g*j+d-g)-u*(u+d-g)
    = g*j*(2*u+d+g*(j-1)) := by ring

theorem pair_chain (a b s k : ℝ) :
    s*(s-1)+(a+b)*s-k*(k+a+b-1)
    = (s-k)*(s+k+a+b-1) := by ring

theorem three_contractions :
    ((0:ℝ)+(-4)*(1/4)*(1/4)+(-4)*(2/27)*2) = -91/108 := by
  norm_num

theorem residual_margin :
    (3:ℝ)*(2*14*40*3+9*48)/65536 < 91/108-1/2 ∧
    (2:ℝ)*135/540 = 1/2 := by norm_num

theorem barrier (center edge radius cap : ℝ)
    (h : edge + radius^2/540 ≤ center)
    (h1 : center ≤ cap) (h2 : -cap ≤ edge) : radius^2/1080 ≤ cap := by
  linarith

theorem example_orders :
    (3:ℝ)-(2-4/3) > 3*(2-4/3) ∧
    (2:ℝ)*3+3*(2-4/3)=8 := by norm_num
end Fusion

#print axioms Fusion.critical_power
#print axioms Fusion.annular_balance
#print axioms Fusion.duality
#print axioms Fusion.ell_two
#print axioms Fusion.pair_polynomial
#print axioms Fusion.pair_chain
#print axioms Fusion.three_contractions
#print axioms Fusion.residual_margin
#print axioms Fusion.barrier
#print axioms Fusion.example_orders
