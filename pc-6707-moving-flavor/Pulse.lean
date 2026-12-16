import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination

namespace Pulse
-- Cleared derivative of the conserved norm and the second integral.
theorem spin (p q u b g : ℝ) :
    2*p*(-(b*(1-u)+g*u)*q)+2*q*((b*(1-u)-g*u)*p)+2*u*(2*g*p*q)=0 := by
  ring

theorem integral (p q u b g : ℝ) :
    2*g*p*(-(b*(1-u)+g*u)*q) - 2*g*q*((b*(1-u)-g*u)*p)
    + 2*b*(1-u)*(2*g*p*q)=0 := by ring

-- x = cosh(s), y = sinh(s), d = g+b*(x^2+y^2).
theorem norm (x y b g : ℝ) :
    4*b*g*(x^2+y^2)+(b*(x^2+y^2)-g)^2=(g+b*(x^2+y^2))^2 := by ring

theorem pulseP (x y b g : ℝ) (h : x^2-y^2=1) :
    g*y*(g+b*(x^2+y^2))-4*b*g*x*x*y =
       -(2*b*g+g*(b*(x^2+y^2)-g))*y := by
  linear_combination -2*b*g*y*h

theorem pulseQ (x y b g : ℝ) (h : x^2-y^2=1) :
    g*x*(g+b*(x^2+y^2))-4*b*g*x*y*y =
        (2*b*g-g*(b*(x^2+y^2)-g))*x := by
  linear_combination 2*b*g*x*h

theorem repeated_bond (a b h : ℝ) :
    (b-a)-(1+h)*(b-a)/2=(1-h)*(b-a)/2 := by ring
end Pulse
