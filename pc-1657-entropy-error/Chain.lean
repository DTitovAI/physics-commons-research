import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace Residual

theorem jump (a : ℝ) : a^3/3 - (a/2)*(a^2/2) = a^3/12 := by ring

theorem packet_power (N a : ℝ) :
    (N*a^2/4)^3 = (3/16)*(N*a)^2*(N*a^4/12) := by ring

theorem thin (w a : ℝ) (hw : 0 ≤ w) (h : w ≤ a) :
    (a*w)^3 ≤ (a^3*w)*a^2 := by
  have ha := le_trans hw h
  have hs := mul_self_le_mul_self hw h
  have hh := mul_le_mul_of_nonneg_left hs (mul_nonneg (pow_nonneg ha 3) hw)
  linarith only [hh]

theorem thick (w a : ℝ) (ha : 0 ≤ a) (h : a ≤ w) :
    (a^2)^3 ≤ (a^3*w)*a^2 := by
  linarith only [mul_le_mul_of_nonneg_left h (pow_nonneg ha 5)]

theorem covariance (u k : ℝ) :
    ((u-k)^2/2)*(u^2/2-k^2/2) -
    (u-k)*(u^3/3-k^3/3-k*(u^2/2-k^2/2)) = -(u-k)^4/12 := by ring

theorem strip_transport (u k d : ℝ) :
    (u^2/2-k^2/2-d)+k*(k-u) = (u-k)^2/2-d := by ring

theorem terminal (h m e c : ℝ) (hh : 0 ≤ h) (he : 0 ≤ e) (hc : 0 ≤ c)
    (h1 : h^4 ≤ 4*m*e) (h2 : m*h ≤ c) (h3 : e ≤ c) :
    h^5 ≤ 4*c^2 := by
  linarith only [mul_le_mul_of_nonneg_right h1 hh, mul_le_mul_of_nonneg_right h2 he,
                 mul_le_mul_of_nonneg_left h3 hc]

theorem contact (r f k z t x : ℝ) :
    (r*z)*(t-k)+(f+k)*z*x = z*(r*(t+f)+(f+k)*(x-r)) := by ring

theorem hessian (z u v : ℝ) :
    z^2*u^2-2*z*u*v+v^2 = (v-z*u)^2 := by ring

end Residual
