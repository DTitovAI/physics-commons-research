import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace Pulse

theorem separated_sign (a b c d : ℝ) (hc : 0 < c)
    (ha : a < b) (hd : d < c) (ha0 : 0 ≤ a) : a*d < b*c := by
  exact lt_of_le_of_lt (mul_le_mul_of_nonneg_left hd.le ha0) (mul_lt_mul_of_pos_right ha hc)

theorem two_point (p g X D H : ℝ) (hp : 0 < p)
    (hH : g*(X*p)+2*D < g*H) :
    -p*(g*H-2*D) < -g*p^2*X := by
  linarith only [mul_lt_mul_of_pos_left hH hp]

theorem left_window (v H p x d : ℝ)
    (h : H-v ≤ p*x+d) (h1 : p*x ≤ H/4) (h2 : d ≤ H/4) :
    H/2 ≤ v := by linarith

theorem mass_forces_decay (g t H m : ℝ)
    (h : (g*H*t/4)*(H/4) ≤ m) : g*t*H^2 ≤ 16*m := by
  linarith

theorem entry (p b c e : ℝ) (hb : 0 ≤ b)
    (hp : p ≤ b/16) (hc : c ≤ b/100) (he : e ≤ b/16) :
    p+c+e ≤ b := by linarith

theorem scaled_pulse (n a m r : ℝ) (h : n*a=m) :
    n*(a*r) = m*r := by rw [← mul_assoc,h]

theorem tail_step (d D L c : ℝ) (h : d ≤ L*D)
    (hD : D ≤ c) (hL : 0 ≤ L) : d ≤ L*c :=
  le_trans h (mul_le_mul_of_nonneg_left hD hL)

theorem contact_defect (p q c e m n k : ℝ) (h : p+c*q=e*m) :
    n*p+c*n*q-e*(k*q^2+n*m) = -e*k*q^2 := by
  linarith only [congrArg (fun x : ℝ => n*x) h]

end Pulse
