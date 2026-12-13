import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination

/- Auxiliary identities for the dispersion example. No PDE formalization. -/
namespace Viscosity

theorem physical_ellipticity (x y : ℝ) :
    x^2 + y^2 ≤ 3*(x*(x+y)+y*(x+2*y)) := by
  nlinarith [sq_nonneg (2*x+3*y),sq_nonneg y]

theorem convexity (x y : ℝ) :
    x^2 + y^2 ≤ 3*(x*(x-y)+y*(-x+2*y)) := by
  nlinarith [sq_nonneg (2*x-3*y),sq_nonneg y]

theorem entropy_dissipation (x y : ℝ) :
    (x-y)*(x+y)+(-x+2*y)*(x+2*y) = 3*y^2 := by ring

theorem characteristic_change (x y : ℝ) :
    ((x+y)+y) - ((x+y)+2*y) = -y ∧
    (x+y)+2*y = x+3*y := by constructor <;> ring

theorem eig_energy (x y u v k r s : ℝ)
    (h1 : r*x - s*y = k^2*u)
    (h2 : r*y + s*x = k^2*v)
    (h3 : r*u - s*v = -k^2*x+k*v-3*k^2*u)
    (h4 : r*v + s*u = -k^2*y-k*u-3*k^2*v) :
    r*(x^2+y^2+u^2+v^2) = -3*k^2*(u^2+v^2) := by
  linear_combination x*h1+y*h2+u*h3+v*h4

theorem no_neutral_mode (x y u v k s : ℝ) (hk : k ≠ 0)
    (h1 : -s*y = k^2*u)
    (h2 : s*x = k^2*v)
    (h3 : -s*v = -k^2*x+k*v-3*k^2*u)
    (h4 : s*u = -k^2*y-k*u-3*k^2*v) :
    x = 0 ∧ y = 0 ∧ u = 0 ∧ v = 0 := by
  have h := eig_energy x y u v k 0 s (by linarith) (by linarith)
    (by linarith) (by linarith)
  have hpos : 0 < 3*k^2 := mul_pos (by norm_num) (sq_pos_of_ne_zero hk)
  have huv : u^2+v^2 = 0 :=
    (mul_eq_zero.mp (show 3*k^2*(u^2+v^2) = 0 by linarith)).resolve_left (ne_of_gt hpos)
  have hu : u = 0 := by nlinarith [sq_nonneg v]
  have hv : v = 0 := by nlinarith [sq_nonneg u]
  subst u
  subst v
  have hkk : -k^2 ≠ 0 := neg_ne_zero.mpr (pow_ne_zero _ hk)
  exact ⟨(mul_eq_zero.mp (show -k^2*x = 0 by linarith)).resolve_left hkk,
    (mul_eq_zero.mp (show -k^2*y = 0 by linarith)).resolve_left hkk,rfl,rfl⟩

theorem slow_residual (k : ℝ) :
    (-3*k^4)^2 - (k^3)^2 + 3*k^2*(-3*k^4) - k*k^3 + k^4
      = k^6*(9*k^2-10) ∧
    2*(-3*k^4)*k^3 + k*(-3*k^4)+3*k^2*k^3 = -6*k^7 := by
  constructor <;> ring

theorem variation_loss (a b : ℝ) (h : 0 < b) (h1 : 1 ≤ a*b)
    (h2 : b ≤ 1) : 1 ≤ a := by
  by_contra! hlt
  nlinarith

theorem rates :
    ((4:ℝ)-3)/(2*4) = 1/8 ∧ 1-(1:ℝ)/4-1/8 = 5/8 := by norm_num
theorem mass_flux (r v m dx dm d : ℝ) (h : m = r*v) :
    d*(dm-v*dx)*r+m*dx = r*(d*dm+(1-d)*v*dx) := by
  rw [h]
  ring

theorem viscous_block (v z h d : ℝ) :
    (1-d)*v*z+d*h-v*z = d*(h-v*z) := by ring

theorem entropy_cost (x y z : ℝ) :
    (x-y)*((1+z)*x+y)+(-x+2*y)*(x+(2+z)*y)
      = 3*y^2+z*((x-y)^2+y^2) := by ring

theorem noncommutation (z : ℝ) :
    (0:ℝ)*(1+z)+1*1 ≠ (1+z)*0+1*0 := by ring_nf; norm_num

theorem peak_scaling (u k t : ℝ) (h : 0 ≤ t)
    (h1 : t*k^4 ≤ 1) (h2 : u*t*k^2 ≤ 1) :
    u*(t*k^3)^2 ≤ 1 := by
  have hn : 0 ≤ t*k^4 := mul_nonneg h (by positivity)
  calc
    u*(t*k^3)^2 = (t*k^4)*(u*t*k^2) := by ring
    _ ≤ (t*k^4)*1 := mul_le_mul_of_nonneg_left h2 hn
    _ ≤ 1 := by simpa using h1

end Viscosity

#print axioms Viscosity.physical_ellipticity
#print axioms Viscosity.convexity
#print axioms Viscosity.entropy_dissipation
#print axioms Viscosity.characteristic_change
#print axioms Viscosity.eig_energy
#print axioms Viscosity.no_neutral_mode
#print axioms Viscosity.slow_residual
#print axioms Viscosity.variation_loss
#print axioms Viscosity.rates
#print axioms Viscosity.mass_flux
#print axioms Viscosity.viscous_block
#print axioms Viscosity.entropy_cost
#print axioms Viscosity.noncommutation
#print axioms Viscosity.peak_scaling
