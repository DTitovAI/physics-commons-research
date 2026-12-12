import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/- Auxiliary algebra for the comparison curve, the matched laws and the
   transfer estimates. No PDE existence or statistical claim is formalized. -/
namespace AngularFlow

theorem strain_eigenvalue (a b c : ℝ) (hs : a+b+c=0) :
    3*a^2 ≤ 2*(a^2+b^2+c^2) := by
  have hc : c = -a-b := by linarith
  rw [hc]
  nlinarith [sq_nonneg (a+2*b)]

theorem strain_cubic (a b c : ℝ) (hs : a+b+c=0) :
    6*(a^3+b^3+c^3)^2 ≤ (a^2+b^2+c^2)^3 := by
  have hc : c = -a-b := by linarith
  rw [hc]
  have h : (a^2+b^2+(-a-b)^2)^3 - 6*(a^3+b^3+(-a-b)^3)^2 =
      2*((a-b)*(b-(-a-b))*((-a-b)-a))^2 := by ring
  linarith [sq_nonneg ((a-b)*(b-(-a-b))*((-a-b)-a))]

theorem comparison_ode (s z : ℝ) :
    63/5-7*z = 28/5 + 11/20*(378/5*s-6*(63/5*s-70/33*(1-z))) := by
  ring

theorem ratio_exponent (s f : ℝ) (h : f ≤ 63/5*s) :
    0 ≤ 2*(19/5*s)+4*(17*s)-6*f := by linarith

theorem order_four_residual (h z w : ℝ) :
    (h+z)^2 - h^2 - 2*h*w = 2*h*(z-w)+z^2 := by ring

theorem even_reflection (r b c h k : ℝ) :
    r^2*(b*h+c*k)^2 - (-r)^2*(b*h-c*k)^2 = 4*r^2*b*c*h*k := by ring

theorem third_match :
    (1:ℝ)/9 + 8/9*(-1/2)^3 = 0 := by norm_num

theorem fifth_gap :
    ((1:ℝ)/9 + 8/9*(-1/2)^5) / (1/9 + 8/9*(-1/2)^2) = 1/4 := by norm_num

theorem cubic_detected (x a b : ℝ) :
    (a*x-b*x^3)/9 + (8/9)*(-1/2)^2*(a*(-x/2)-b*(-x/2)^3) =
      -b*x^3/12 := by ring

theorem angular_radius (g k n : ℝ) (h : k^2 + g^2 = 1) :
    k^2 + (g+n/2)^2 = 1+n*g+n^2/4 := by nlinarith

theorem first_angle_test (g : ℝ) :
    ((1:ℝ)/2)^4 / 4 * (1/2)^2 * g^2 = g^2/256 := by ring

theorem missing_mass (s d : ℝ) (hs : 0 ≤ s) (hs' : s ≤ 3/100000)
    (hd : d ≤ 2/1000000*(3006/625)*(6/5)) :
    99998/100000 < 1-s^2-d := by
  nlinarith [mul_nonneg (show 0 ≤ 3/100000-s by linarith)
    (show 0 ≤ 3/100000+s by linarith)]

theorem half_gap (x y r : ℝ) (h : 9999/10000 < x-y) :
    9999/20000 < |x-r| ∨ 9999/20000 < |y-r| := by
  by_cases hx : 9999/20000 < |x-r|
  · exact Or.inl hx
  · right
    linarith [le_abs_self (x-r),neg_le_abs (y-r)]

theorem perturbed_separation (x y v w d : ℝ) (hv : 0 ≤ v)
    (hv' : v ≤ 96/1000) (hw : 99996/100000-56/1000 ≤ w)
    (hd : d ≤ 2/1000000*(3006/625)*(6/5)*(21/10))
    (hx : 1-v^2-d ≤ x) (hy : y ≤ 1-w^2) :
    88/100 < x-y := by
  have a := mul_nonneg (show 0 ≤ 96/1000-v by linarith) (show 0 ≤ 96/1000+v by linarith)
  have b := mul_nonneg (show 0 ≤ w-(99996/100000-56/1000) by linarith)
    (show 0 ≤ w+(99996/100000-56/1000) by linarith)
  nlinarith

#print axioms strain_eigenvalue
#print axioms strain_cubic
#print axioms comparison_ode
#print axioms ratio_exponent
#print axioms order_four_residual
#print axioms even_reflection
#print axioms third_match
#print axioms fifth_gap
#print axioms cubic_detected
#print axioms angular_radius
#print axioms first_angle_test
#print axioms missing_mass
#print axioms half_gap
#print axioms perturbed_separation
end AngularFlow
