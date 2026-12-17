import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace OneBitBelt

theorem density_budget (b h c e m B : ℝ) :
    (b-e*B)+(c+(e-m)*B)+(h+m*B) = b+c+h := by ring

theorem cap_budget (c e R o : ℝ) (hc : 0 ≤ c) (ho : 997*c ≤ 1000*o)
    (hr : 8*R ≤ c) (he : 100*e ≤ 113*R) : e ≤ o := by linarith

theorem allowance :
    (2.22 : ℝ)*(0.002001+2*0.00113/0.997) < 0.01 ∧
    (2.22 : ℝ)*0.002001+2*0.000561/0.74 < 0.01 := by
  constructor <;> linarith

theorem complement_edge (a b : ℝ) :
    (1-a)*(1-b) = 1-(a+b)+a*b := by ring

theorem tangent_edge (x y m n r s : ℝ)
    (bound : (2*x-m)*(2*y-n) ≤ r*s) :
    4*x*y ≤ 2*m*y + 2*n*x - m*n + r*s := by linarith

theorem upper_product (x y low high : ℝ) (hx : x ≤ high) (hy : low ≤ y) :
    x*y ≤ high*y + low*x - high*low := by
  linarith [mul_nonneg (sub_nonneg.mpr hx) (sub_nonneg.mpr hy)]

theorem plane_numerator (x y c r A B : ℝ) :
    (r+c*A) + x*(A+c*r) + y*B =
    (1+c*x)*r + (c+x)*A + y*B := by ring

theorem gram_plane (u c : ℝ) :
    (c-c*(1-u^2+c^2)-c*u^2+c^3 = 0) ∧
    (1-u^2+c^2-2*c^2+c^2*u^2 = (1-u^2)*(1-c^2)) ∧
    (u^2-2*c^2+c^2*(1-u^2+c^2) = (u^2-c^2)*(1-c^2)) := by
  constructor
  · ring
  · constructor <;> ring

theorem bob_coin (u v r s : ℝ)
    (h : u^2+v^2=1) (k : r^2+s^2=1) : u*r+v*s ≤ 1 := by
  nlinarith [sq_nonneg (u-r), sq_nonneg (v-s)]

end OneBitBelt
