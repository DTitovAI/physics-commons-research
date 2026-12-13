import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp

/- Algebra for the transverse response and the initial layer.
   The analytic statements are proved in proof.md and layer.md. -/
namespace InitialDeformation

theorem transverse_energy (a q r z v : ℝ) :
    2*z*(-a*z-a*q*v)+2*a*q*v*(z-r*v) =
    -2*a*z^2-2*a*q*r*v^2 := by ring

theorem damped_kernel (a r : ℝ) (ha : 0 < a) (hr : 0 < r) :
    4*a/(a+r)^2 ≤ 1/r := by
  have hp : 0 < a+r := by linarith
  rw [div_le_div_iff₀ (pow_pos hp 2) hr]
  nlinarith [sq_nonneg (a-r)]

theorem eliminate_velocity (a q r z v : ℝ) :
    -a*z-a*q*v-r*(z-r*v)+(a+r)*(z-r*v)+a*(r+q)*v = 0 := by ring

theorem roots (a q r x y : ℝ)
    (hs : x+y=a+r) (hp : x*y=a*(r+q)) :
    x^2-(a+r)*x+a*(r+q)=0 := by
  rw [← hs, ← hp]
  ring

theorem slow_root (q r h : ℝ) (d : ℝ) (hd : d=r+q) :
    h*(d+h*q*d)^2-(1+h*r)*(d+h*q*d)+d =
      h^2*q*d*(r+2*q+h*q*d) := by
  rw [hd]
  ring

theorem gap_coefficient (q r h : ℝ) :
    (1+h*(r+2*q))*(1+h*r-2*h*(r+q+h*q*(r+q)))-1 =
    -h^2*((r+2*q)^2+2*q*(r+q)*(1+h*(r+2*q))) := by ring

theorem shear_determinant (l : ℝ) : (1+l^2)*1-l*l=1 := by ring

theorem normal_stretch (a b l : ℝ) :
    (a+2*l*b+l^2)-(b+l)^2=a-b^2 := by ring

theorem fast_composition (s f i q r : ℝ) :
    (s+f-i)*q-s*q+r*(f-i)=(q+r)*(f-i) := by ring

end InitialDeformation
