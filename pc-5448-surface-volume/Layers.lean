import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith

namespace DensityCheck

-- Scalar verification of the coupling. x and y stand for Phi(t) and Phi(t+delta).
theorem marginal (x y w : ℝ) (k : ℕ) (hy : 0 < y)
    (weight : w ^ k = x / y) : y * w ^ k = x := by
  rw [weight, mul_div_cancel₀ x hy.ne']

theorem markLoss (w : ℝ) (hw : 0 ≤ w) (hu : w ≤ 1) (k : ℕ) :
    1 - w^k ≤ (k : ℝ) * (1 - w) := by
  induction k with
  | zero => simp
  | succ k ih =>
    rw [pow_succ, Nat.cast_succ]
    have h : w^k ≤ 1 := pow_le_one₀ hw hu
    nlinarith [mul_nonneg (sub_nonneg.mpr h) (sub_nonneg.mpr hu)]

-- If the final list has two classes then each preceding list has at least
-- twice as many. A single class may persist forever.
theorem contraction (u : ℕ → ℕ)
    (step : ∀ j, u (j+1) ≤ 1 ∨ 2 * u (j+1) ≤ u j) (k : ℕ)
    (last : 1 < u k) : 2^k * u k ≤ u 0 := by
  induction k with
  | zero => simp
  | succ k ih =>
    have h := (step k).resolve_left (Nat.not_le.mpr last)
    have hk : 1 < u k := by omega
    rw [pow_succ, mul_assoc]
    exact le_trans (Nat.mul_le_mul_left _ h) (ih hk)

theorem connected (u : ℕ → ℕ)
    (step : ∀ j, u (j+1) ≤ 1 ∨ 2 * u (j+1) ≤ u j) (k : ℕ)
    (budget : u 0 < 2^k) : u k ≤ 1 := by
  by_contra h
  have hl := Nat.lt_of_not_ge h
  have h₁ : 2^k ≤ 2^k * u k := Nat.le_mul_of_pos_right _ (by omega)
  exact (Nat.not_le.mpr budget) (le_trans h₁ (contraction u step k hl))

-- Mass transfer after trimming the window.
theorem mass (t e : ℝ) (h : t ≤ 1) (he : 0 < e) (hs : e < t) :
    t-e < (1-e/4)^2 * (t-e/4) := by
  nlinarith [mul_pos (sq_pos_of_pos he) (show 0 < t-e/4 by linarith),
    mul_nonneg he.le (sub_nonneg.mpr h), sq_nonneg e]
end DensityCheck
