import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

/- Scalar and counting parts of the comparison. -/
namespace ThermalGate

-- Weight of all possible sets of erased decorations on m sites.
def folded (u : ℝ) : ℕ → ℝ
  | 0 => 1
  | m+1 => folded u m + u * folded u m

theorem folded_eq (u : ℝ) (m : ℕ) : folded u m = (1 + u)^m := by
  induction m with
  | zero => simp [folded]
  | succ m ih => rw [folded, ih, pow_succ]; ring

-- k possible nonempty initial runs for a chain of length k+1.
def front (u : ℝ) : ℕ → ℝ
  | 0 => 0
  | k+1 => front u k + u * folded u (k+1)

theorem mass_eq (u : ℝ) (k : ℕ) :
    folded u (k+1) + front u k = 2 * (1+u)^(k+1) - (1+u) := by
  have h : front u k = (1+u)^(k+1) - (1+u) := by
    induction k with
    | zero => simp [front]
    | succ k ih =>
      rw [front, ih, folded_eq, pow_succ (1+u) (k+1)]
      ring
  rw [h, folded_eq]
  ring

theorem folded_bound (u : ℝ) (hu : 0 ≤ u) (k : ℕ) :
    (1+u)^(k+1) ≤ folded u (k+1) + front u k ∧
    folded u (k+1) + front u k ≤ 2*(1+u)^(k+1) := by
  have h : (1+u)^1 ≤ (1+u)^(k+1) :=
    pow_le_pow_right₀ (by linarith : (1:ℝ) ≤ 1+u) (by omega)
  rw [pow_one] at h
  rw [mass_eq]
  constructor <;> linarith

-- The transit probability is charged to a single boundary word of weight u.
theorem escape_bound (Z u T M a b : ℝ) (hu : 0 ≤ u)
    (hT : 0 ≤ T) (hM : 0 ≤ M) (ha : 0 < a) (haZ : a ≤ Z)
    (h : b ≤ M*T*(u/Z)) : b ≤ M*T*u/a := by
  rw [← mul_div_assoc] at h
  exact h.trans (div_le_div_of_nonneg_left (by positivity) ha haZ)

-- Odd translations turn the path comparison into a decay estimate.
theorem odd_comparison (V E C : ℝ) (hc : 0 < C) (h : 4*V ≤ C*E) :
    4 / C * V ≤ E := by
  rw [div_mul_eq_mul_div]
  apply (div_le_iff₀ hc).2
  rw [mul_comm E]
  exact h

end ThermalGate
