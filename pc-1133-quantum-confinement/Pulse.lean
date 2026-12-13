import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/- Algebraic identities and one comparison from the written proof. -/
namespace Pulse

theorem radial_first (P s c Q : ℝ) :
    (P * Q * s * c)*s + P*c*(1-Q*s^2) = P*c := by ring

theorem radial_second (P s c Q : ℝ) (h : s^2+c^2=1) :
    (P*Q*s*c)*c - P*s*(1-Q*s^2) = (Q-1)*P*s := by
  linarith only [congrArg (fun z : ℝ => P*Q*s*z) h]

theorem oscillatory_mean (s c : ℝ) (h : s^2+c^2=1) :
    2*s-s^2+1/2 = 2*s+(c^2-s^2)/2 := by linarith

theorem phase_change (h F v : ℝ) :
    h*F = h*F*v+h*F*(1-v) := by ring

theorem radial_flux (eta T F : ℝ) :
    eta*T*F + 2*(-eta*T*F/2) = 0 := by ring

theorem moving_tail (R a h H L m : ℝ) (hs : 0 ≤ h)
    (hR : L*m*m ≤ R-a) (hL : 0 ≤ L) (hm : 0 ≤ m)
    (hl : 1 ≤ 16*m*h) (hb : (R-a)*h ≤ H) : L*m/16 ≤ H := by
  linarith only [mul_le_mul_of_nonneg_right hR hs,
    mul_le_mul_of_nonneg_left hl (mul_nonneg hL hm), hb]

end Pulse
