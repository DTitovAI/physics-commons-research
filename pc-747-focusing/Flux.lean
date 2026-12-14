import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.LinearCombination

/- Supplementary algebraic controls for the focusing and flux estimates. -/
namespace LocalAngles

theorem perpendicularMoment (c s u v : ℝ) (unit : c^2+s^2=1) :
    -s*(-s*u+c*v) = u-c*(c*u+s*v) ∧
    c*(-s*u+c*v) = v-s*(c*u+s*v) := by
  constructor
  · linear_combination u * unit
  · linear_combination v * unit

theorem radialGeometry (x y r : ℝ) :
    x^2+y^2-r^4 = 2*r^2*(x-r^2)+(x-r^2)^2+y^2 := by ring

theorem scaleVolume (r : ℝ) (hr : 0 < r) :
    (r^4*r^3*r)/r^8 = 1 ∧ r^6*r/r^8 = 1/r ∧ r^6/r^8 = 1/r^2 := by
  constructor
  · field_simp
  constructor <;> field_simp

theorem smallBranch (x c a : ℝ) (hn : 0 ≤ x)
    (hcut : 2*c*x ≤ 1) (h : x ≤ c*(a+x^2)) : x ≤ 2*c*a := by
  nlinarith [mul_le_mul_of_nonneg_right hcut hn]

theorem fluxBalance (m rho p dE EJ error : ℝ)
    (heq : m + p/2 + dE = -error + rho/2 * error - EJ) :
    m + (1-rho/2)*error = -(p/2) - dE - EJ := by linarith

theorem fluxGap (rho m : ℝ) (h : rho ≤ 1) :
    (1-rho/2)*(m/(2-rho)) = m/2 := by
  have hpos : 0 < 2-rho := by linarith
  field_simp

theorem relativeDiffusion (x y : ℝ) (hy : y ≤ 1) (hx : x ≤ 1) :
    1/(2-x)-1/(2-y) = (x-y)/((2-x)*(2-y)) := by
  have h1 : 0 < 2-x := by linarith
  have h2 : 0 < 2-y := by linarith
  field_simp
  ring

theorem normSplit (a b : ℝ) :
    a*b ≤ a^2/4+b^2 := by nlinarith [sq_nonneg (a-2*b)]

end LocalAngles
