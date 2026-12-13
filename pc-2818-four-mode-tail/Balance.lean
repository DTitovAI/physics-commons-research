import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith

/- Algebra in the proof, separate from the SDE and the finite certificate. -/
namespace CascadeFour

theorem invariant_derivative (x c s : ℝ) :
    (1-2*x)*(1+2*c)*(2*x*(1-x)*s) +
    (-2*x*(1-x)*s)*((1-2*x)*(1+2*c)) = 0 := by ring

theorem branch_speed (x c s : ℝ) (h : c^2+s^2=1) :
    (2*x*(1-x)*s)^2 =
    (3*x*(1-x)-x*(1-x)*(1+2*c))*(x*(1-x)+x*(1-x)*(1+2*c)) := by
  calc
    _ = 4*x^2*(1-x)^2*(1-c^2) := by rw [show 1-c^2=s^2 by linarith]; ring
    _ = _ := by ring

theorem face_equation (c s : ℝ) (h : c^2+s^2=1) :
    (1+2*c)*(-2/5*s+4/5*c) + (2/5)*(-2/5*c-4/5*s) +
    2*(s-4/5)*(1+2/5*c+4/5*s) = 0 := by
  linarith

theorem face_positive (c s : ℝ) (h : c^2+s^2=1) :
    1/10 < 1+2/5*c+4/5*s := by
  have aux : (2*c+4*s)^2 ≤ 20 := by nlinarith [sq_nonneg (4*c-2*s)]
  nlinarith [sq_nonneg (2*c+4*s+9/2)]

theorem dissipation (v T f : ℝ) (hT : 0 < T) (hf : 101/100 ≤ f)
    (hv : (2*(4/5)-1/100)*v ≥ 4/5*T*f) :
    2*v ≥ 808/795*T := by
  nlinarith [mul_nonneg (le_of_lt hT) (sub_nonneg.mpr hf)]

theorem incompatible (a b t u d : ℝ) (ht : 0 < t) (hu : 0 < u)
    (h : d ≤ 101/100*(t+u)) (hl : 808/795*t ≤ 2*a)
    (hr : 808/795*u ≤ 2*b) (hs : 2*(a+b) ≤ d) : False := by
  linarith

end CascadeFour
