import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

namespace Cloud

theorem comparison_source (r d u v vt vx bt bx p pr : ℝ) :
    -vt*(d*u) - vx*(d*u^2+p) + (v*vt-bt)*d + (v*vx-bx)*(d*u)
       + r*bt + vx*pr + v*r*bx =
    -d*(u-v)*(vt+v*vx+bx) - vx*(d*(u-v)^2+p-pr) - (d-r)*(bt+v*bx) := by
  ring

theorem relative_flux (d u v h p b pr : ℝ) :
    u*(d*u^2/2+h+p) - v*(d*u^2+p) + (v^2/2-b)*(d*u) + v*pr =
    u*(d*(u-v)^2/2+h-b*d+pr) + (u-v)*(p-pr) := by
  ring

theorem gas_reduction (r d s b w h hr p pr g : ℝ)
    (hp : p=(g-1)*h) (hq : pr=(g-1)*hr) (hb : b*r=hr+pr) :
    -s*(d*w^2+p-pr) - (d-r)*(-(g-1)*s*b) =
    -s*(d*w^2+(g-1)*(h-b*d+pr)) := by
  rw [hp]
  linear_combination -(g-1)*s*hb + s*hq

theorem collar_acceleration (h y : ℝ) :
    h*(1-y) - h*((1-y)^2-2*y*(1-y)) = 3*h*y*(1-y) := by ring

theorem collar_cost (h D y : ℝ) (hy : 0 ≤ y) (hz : y ≤ 1) (hd : 0 ≤ D) :
    D*(3*h*y*(1-y))^2 ≤ 9*h*(h*D*y*(1-y)^2) := by
  have ht : 0 ≤ (9*h^2*D*(1-y)^2)*(y*(1-y)) :=
    mul_nonneg (mul_nonneg (mul_nonneg (mul_nonneg (by norm_num) (sq_nonneg _)) hd)
      (sq_nonneg _)) (mul_nonneg hy (by linarith))
  linarith only [ht]

theorem vacuum_absorb (rho w b : ℝ) (hr : 0 ≤ rho) :
    rho*w*b ≤ rho*w^2/2 + rho*b^2 := by
  linarith only [mul_nonneg hr (sq_nonneg (w-b)),mul_nonneg hr (sq_nonneg b)]

theorem quadratic_peak (s : ℝ) (h : s^2=2) (hp : 0 < s) :
    3*(s-1)/2 < 1 := by nlinarith

theorem clock_upper (s y : ℝ) (h : s^2=2) (hp : 0 < s) :
    2*(1-y)*y ≤ (s-1)*(1+y^2) := by
  have eq : (s-1)*(1+y^2) - 2*(1-y)*y =
      (s+1)*(y-(s-1))^2 := by
    linear_combination (2*y-s+1)*h
  have ha : 0 ≤ s+1 := by nlinarith
  linarith only [eq,mul_nonneg ha (sq_nonneg (y-(s-1)))]

theorem symmetric_cost (d r u v b c h g p q : ℝ)
    (hb : b*d=h+p) (hc : c*r=g+q) :
    (d*(u-v)^2/2+h-c*d+q)+(r*(v-u)^2/2+g-b*r+p) =
    ((b-u^2/2)-(c-v^2/2))*(d-r)+(u-v)*(d*u-r*v) := by
  linear_combination -hb-hc

theorem max_slope (P S a l : ℝ) (hp : 0 ≤ P) (hs : S ≤ P)
    (hl : l ≤ 0) (ha : a+l=1) :
    -P*(a*P+l*S) ≤ -P^2 := by
  have hx : l*P ≤ l*S := mul_le_mul_of_nonpos_left hs hl
  have he : P ≤ a*P+l*S := by linarith [congrArg (fun x : ℝ => x*P) ha]
  linarith [mul_le_mul_of_nonneg_left he hp]

end Cloud
