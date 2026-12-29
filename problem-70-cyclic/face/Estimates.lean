import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/- Scalar sublemmas only. Matrix reductions and integration are in the written proofs. -/
namespace APPTBoundary

theorem white_ball (a b g : ℝ) :
    8*(a^2+2*b^2+8*g^2)-(a+8*g)^2=7*a^2+16*b^2-16*a*g := by
  ring

theorem weighted_cost (t q h : ℝ) (cost₁ : 4*t^2 ≤ h) (cost₂ : 8*q*t^2 ≤ 3-h) :
    (4+8*q)*t^2 ≤ 3 := by
  linarith

theorem ball_translation (u v : ℝ) :
    (9+u)^2-8*(9+2*u+v)=(u+1)^2+8-8*v := by
  ring

theorem chart (L k x z : ℝ) :
    (1+L-x)*(1+L) - (k+L)*(z*(1+L)+(1-z)*(1+L-x))
    = (1+L)*(1-k)-x*(1-k+(k+L)*z) := by
  ring

theorem cost_gap (a b s r : ℝ) (h₁ : a + b ≤ s)
    (h₃ : r ≤ a) : 2*(r+b) ≤ 2*s := by
  linarith

theorem square_gap (s r t q : ℝ)
    (ht : 2*t^2-t-2=0) (hq : q=2*t-2) :
    1+s^2+r^2-t*(s+r+s*r-r^2)
    = (2+t)/4*(1-s)^2+(1+t)*(r-q*(1+s)/2)^2 := by
  rw [hq]
  have e : 1+s^2+r^2-t*(s+r+s*r-r^2) -
      ((2+t)/4*(1-s)^2+(1+t)*(r-(2*t-2)*(1+s)/2)^2)
      = (2*t^2-t-2)*((1+s)*r - (2*t-1)*(1+s)^2/4) := by ring
  rw [ht, zero_mul] at e
  exact sub_eq_zero.mp e

theorem spectral_displacement (t a d r f g k : ℝ) (ht : 0 < t)
    (hr : 0 < r) (hg : 0 < g)
    (h : f+(t/2)*r*d^2 ≤ k*a) (p : 0 < 2*t*(f-k*a)+g^2*r) :
    t*d < g := by
  have u : r*(t*d)^2 < r*g^2 := by
    nlinarith [mul_le_mul_of_nonneg_left h (le_of_lt ht)]
  have v := lt_of_mul_lt_mul_left u (le_of_lt hr)
  by_contra! w
  nlinarith [mul_nonneg (sub_nonneg.mpr w) (show 0 ≤ t*d+g by linarith)]

theorem charge (t d c z k e : ℝ)
    (hd : t*d < 7/20*c-k)
    (hk : z+e ≤ k) (hz : 0 ≤ z) :
    t*d+e < 7/20*(c-5*z/2) := by
  linarith

end APPTBoundary
