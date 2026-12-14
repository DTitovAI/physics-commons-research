import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity

/- Auxiliary inequalities and reduction identities, in isolation. -/
namespace MassNormalization

theorem inner_disk (M a R r : ℝ) (ha : 0 < a) (hR : 0 < R)
    (h : 5 * a * R = 7 * M) (hr : 0 ≤ r) (hsmall : r ≤ R / 42) :
    30 * a / 29 ≤ M / (r + 2 * R / 3) := by
  rw [le_div_iff₀ (by positivity : 0 < r + 2 * R / 3)]
  nlinarith [mul_le_mul_of_nonneg_left hsmall ha.le]

theorem outer_disk (M a R p : ℝ) (ha : 0 < a) (hR : 0 < R)
    (h : 5 * a * R = 7 * M) (hp : 3 ≤ p) :
    4 * M / (p * R) < a := by
  have hpos : 0 < p := by linarith
  rw [div_lt_iff₀ (by positivity : 0 < p * R)]
  nlinarith [mul_le_mul_of_nonneg_right hp (show 0 ≤ a * R by positivity),
    show 0 < a * R by positivity]

theorem gain (p x δ : ℝ) (hp : 1 ≤ p) (hx : x ≤ 1) :
    p*(x-1/2+δ) ≤ x - (1-p/2-p*δ) := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hp) (sub_nonneg.mpr hx)]

theorem strict_lyapunov (d e m : ℝ) (hd : 0 < d)
    (hdm : d < m) (hc : m^2 ≤ d*e) : d < e := by
  by_contra! hf
  nlinarith [mul_le_mul_of_nonneg_left hf hd.le,
    mul_pos (sub_pos.mpr hdm) (show 0 < m + d by linarith)]

theorem constraint_transport (hs hz hss hsz hzz v vs vz : ℝ) :
    -hz*((-hsz*v-hz*vs) + (hsz*v+hs*vz)) +
      hs*((hss*v+hs*vs) - (-hzz*v-hz*vz)) =
    (hs^2+hz^2)*vs + hs*(hss+hzz)*v := by ring

theorem stress_difference (v w : ℝ) :
    (v^2*(v^2-w^2)+w^2*(w^2-v^2))/2 = (v^2-w^2)^2/2 := by ring

-- After clearing one factor f = 1-2γm/r in the derivative
-- of the spherical Komar flux, the correction terms cancel.
theorem komar_cancel (r f γ P D m t : ℝ)
    (ode : r^2*f*t = m + γ*r^3*P) :
    r^2 * (f * (-γ*r^3*(D+γ*P)*t)
       + γ * f * t * (m + γ*r^3*P))
       + γ * (r^3*D-m) * (m + γ*r^3*P) = 0 := by
  calc
    _ = γ * (r^3*D-m) * ((m + γ*r^3*P) - r^2*f*t) := by ring
    _ = 0 := by rw [ode]; ring

end MassNormalization
