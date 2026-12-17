import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

/- Auxiliary real inequalities in Sections 2 and 5. -/
namespace Pentagon

theorem poly (h x : ℝ) (hx : x^2+x=1) :
    (5*x-1)*(h+x)*(2*h+x)-(2+2*h^2)*(2*h+x)+(h+x) =
    (1-h)*(4*h^2+(6-8*x)*h+10*x-6) := by
  have e : (15*h+5*x-6)*(x^2+x-1)=0 := by rw [hx]; ring
  linarith only [e]

theorem remainder (h x : ℝ) (h0 : 0 ≤ h) (h1 : h ≤ 1)
    (hx : x^2+x=1) (xp : 0 ≤ x) :
    0 ≤ (1-h)*(4*h^2+(6-8*x)*h+10*x-6) := by
  have e : 0 ≤ 10*x-6 := by nlinarith
  have f : 0 ≤ 6-8*x := by nlinarith
  apply mul_nonneg (sub_nonneg.mpr h1)
  linarith [mul_nonneg f h0, sq_nonneg h]

theorem square (h x p : ℝ) :
    ((1-p)^2*(h+x)+p^2*h)*(2*h+x)-h*(h+x) =
    ((2*h+x)*p-(h+x))^2 := by ring

theorem slack (a w : ℝ) (ha : 707/1000 ≤ a) (hw : 2/5 ≤ w) :
    a*w*(2*a-4/5*(1+a)) ≥ 7/1000*(1+a) := by
  have hw' : a*w ≥ a*(2/5) := by nlinarith
  have he : 2*a-4/5*(1+a) ≥ 0 := by linarith
  nlinarith [mul_le_mul_of_nonneg_right hw' he, sq_nonneg (a-707/1000)]

theorem final_error (q R r k t : ℝ) (hk : k^2 ≤ t^2)
    (hR : R^2 ≤ 2*q^2+2*r^2) :
    7/1000*t^2*q^2-2000/1000000*k^2*R^2 ≥ -4/1000*t^2*r^2 := by
  linarith only [mul_le_mul_of_nonneg_right hk (sq_nonneg R),
    mul_le_mul_of_nonneg_left hR (sq_nonneg t), mul_nonneg (sq_nonneg t) (sq_nonneg q)]

theorem gap (g r l u : ℝ) (hr : 0 ≤ r) (hrg : r ≤ g/8)
    (hu : u ≤ 4) (h : u-l ≤ g/2) : (1+r)*u-l ≤ g := by
  nlinarith
end Pentagon
