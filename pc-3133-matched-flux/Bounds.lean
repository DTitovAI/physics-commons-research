import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination

/- Auxiliary exact algebra. Analytic limits and the NS construction are on paper. -/
namespace FluxWindow

theorem shear_cancellation (b db v d2v nu : ℝ)
    (hv : v-nu*d2v=2*b*db) : -2*b*db + v - nu*d2v = 0 := by linarith

theorem signed_coefficient : 3*2*(-(1:ℝ)/4)*(-1)=3/2 := by norm_num

theorem shear_power : (1:ℝ)/2 + (1/4:ℝ)^2/2 = 17/32 := by norm_num

theorem core_margins (d : ℝ) (hd : d < 1/12) :
    (1/2+d)/3 < 5/24 ∧ (1/3:ℝ)*4/3 > 2*(5/24) ∧
    1/3 < 1/2-d ∧ 1/2+d < 4/5 := by
  constructor
  · linarith
  · constructor
    · norm_num
    · constructor <;> linarith

theorem switching_gap (d : ℝ) :
    (2-8*d)/4 - (1/2-d) = -d ∧
    (1/2+d) - (2+8*d)/4 = -d := by
  constructor <;> ring

theorem a_dominates (d p : ℝ) (hu : d < 1/12) (hp : 3 ≤ p) :
    d ≤ -(2-8*d)*(1-p/4)+(1/2-d)*p/3 := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hp) (sub_nonneg.mpr hu.le)]

theorem b_dominates (d p : ℝ) (hd : 0 ≤ d) (hp : 3 ≤ p) :
    d ≤ (2+8*d)*(p/2-1)-2*(1/2+d)*p/3 := by
  nlinarith [mul_nonneg hd (sub_nonneg.mpr hp)]

theorem core_low_orders (p : ℝ) (hp : p < 3) :
    -2*(1-p/4)+p/6 < 0 ∧ 2*(p/2-1)-p/3 < 0 := by
  constructor <;> linarith

theorem reverse_square (d s m c : ℝ)
    (h : d ≤ 4*s + c*m) (ht : 4*s ≤ d/2) : d/2 ≤ c*m := by linarith

theorem unit_input (rho l h x y : ℝ)
    (hE : (1-rho)*x+rho*(l*y^2+h*y)=1) :
    1-rho*l*y^2=(1-rho)*x+rho*h*y := by linarith

theorem carrier_stress (x b db J : ℝ) (h : x*db = db) :
    ((x+b*db*J)^2-(x-b*db*J)^2)/2=2*b*db*J := by
  linear_combination 2*b*J*h

theorem switching_velocity (b db v u w : ℝ) (h : u=w) :
    2*b*db*v+b^2*u-(b^2*w+2*b*db*v)=0 := by rw [h]; ring

theorem match_marks (r z a b : ℝ)
    (h : a=r-z^2*b) (k : (z^4-z^2)*b=1-r) :
    a+z^2*b=r ∧ a+z^4*b=1 := by
  constructor <;> linarith

theorem odd_carriers (u v w x y z : ℝ) :
    ((u+x)*(v+y)*(w+z)+(u-x)*(v-y)*(w-z))/2 =
    u*v*w + u*y*z + x*v*z + x*y*w := by ring

theorem mark_amplitude (h u v w x y z : ℝ) :
    (h^2*u)*(h*y)*(h*z)+(h*x)*(h^2*v)*(h*z)+(h*x)*(h*y)*(h^2*w)
    =h^4*(u*y*z + x*v*z + x*y*w) := by ring

theorem fourth_phase (a b x : ℝ) :
    ((x^2*a+x*b)^4 + (x^2*a-x*b)^4)/2 =
    x^8*a^4 + 6*x^6*a^2*b^2 + x^4*b^4 := by ring

theorem low_fourth : (3:ℝ)/128 * (3/8 + 6/4 * (1/4) + 3/128)
    = 297/16384 := by norm_num

theorem carrier_fourth : (4:ℝ)*(3/2)*(1+3/4+3/128)*(9/4)
    = 6129/256 := by norm_num

end FluxWindow
