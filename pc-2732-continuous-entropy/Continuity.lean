import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

namespace ContinuousEntropy

-- The left row of the polynomial eigenvector equation, without a square root.
theorem eigenline (a b s : ℝ) (h : s^2 = 1+a/2+9*b^2/16) :
    (b/2) * (s + 3*b/4) + (1+a/2) = (s-b/4) * (s+3*b/4) := by
  nlinarith

-- s may be either signed square root.
theorem directionalSpeed (b s : ℝ) (h : s ≠ 0) :
    (s+3*b/4)/(4*s) - 1/4 + 9*b/(16*s) = 3*b/(4*s) := by
  field_simp
  ring

-- The two signs of a localized restriction defect force zero.
theorem noDefect (a b : ℝ)
    (h : ∀ k : ℝ, a + k*b ≤ 0) : b = 0 := by
  by_contra hb
  have e := h ((1-a)/b)
  rw [div_mul_cancel₀ _ hb] at e
  linarith

-- No cancellation of the pure selected mode by a same-family variance.
theorem opposite (g h c d r s v : ℝ) (hg : g ≠ 0)
    (hp : g*c + h*d = 0) (hq : r*c + s*d = v) (hv : v ≠ 0) : d ≠ 0 := by
  intro hd
  rw [hd, mul_zero, add_zero] at hp hq
  have hc := (mul_eq_zero.mp hp).resolve_left hg
  rw [hc, mul_zero] at hq
  exact hv hq.symm

-- Finite mass estimate for effective steering when the scale inequality is saturated.
theorem reserve (q F G H a err u v : ℝ)
    (left : q*F ≤ u) (right : v ≤ H)
    (update : u-v ≤ a+q*(F-G)*(1-err)+q*G) :
    q*(F-G)*err - H ≤ a := by
  linarith

theorem localUniqueness (D k : ℝ) (hd : 0 ≤ D) (hk : k < 1)
    (hc : D ≤ k*D) : D = 0 := by
  by_contra h
  have hp : 0 < D := lt_of_le_of_ne hd (Ne.symm h)
  nlinarith [mul_pos (sub_pos.mpr hk) hp]

end ContinuousEntropy
