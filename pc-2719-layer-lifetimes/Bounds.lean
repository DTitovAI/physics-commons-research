import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/- Supplementary algebra. The Navier-Stokes, control and probability arguments
   are given in writing. -/
namespace LayerCrossings

theorem quiet_absorption (a y k : ℝ) :
    2*a*k*y ≤ a^2*y^2/2 + 2*k^2 := by
  nlinarith [sq_nonneg (a*y-2*k)]

theorem inner_trial (A R D p c : ℝ) (hc : 0 ≤ c)
    (hp : 2*c*(1+A*R+D)=p) :
    1-p+c*(A*R+D) ≤ 1-p/2 := by
  linarith

theorem outer_trial (A R D V c : ℝ) (hA : A ≤ 1)
    (hD : 0 ≤ D) (hc : 0 ≤ c) (hV : R ≤ V) :
    (1+c*(A*V+D))*(1+c*R) ≤ (1+c*(A*R+D))*(1+c*V) := by
  have h := mul_nonneg (mul_nonneg hc (sub_nonneg.mpr hV))
    (add_nonneg (sub_nonneg.mpr hA) (mul_nonneg hc hD))
  linarith

theorem shell_factor (i j k l : ℝ) :
    ((-j)*k+i*l)*(k^2+l^2) + ((-l)*i+k*j)*(i^2+j^2)
      = (i*l-j*k)*((k^2+l^2)-(i^2+j^2)) := by ring

theorem neighbor (m : ℝ) :
    (m*0-1*(-m))*((m^2+1^2)-((-m)^2+0^2))=m := by ring

theorem switching_test (q r t y : ℝ) (h : q ≤ r*t+y) (hy : y ≤ q/2) :
    q ≤ 2*r*t := by linarith

theorem crossing_speed (s w : ℝ) :
    (s+w)^2 ≤ 2*(s^2+w^2) := by
  nlinarith [sq_nonneg (s-w)]

end LayerCrossings
