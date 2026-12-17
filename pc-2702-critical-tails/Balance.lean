import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace ShellCost

-- The normalized derivatives of consecutive Taylor terms telescope.
theorem telescope (g : ℕ → ℝ) (m : ℕ) :
    ∑ i ∈ Finset.range m, (g (i+1) - g i) = g m - g 0 := by
  induction m with
  | zero => simp
  | succ n ih =>
    rw [Finset.sum_range_succ, ih]
    ring

-- Restoring the new top term on a step where the order is raised.
theorem order_change (atOld atNew remainder extra : ℝ)
    (h : atNew - atOld = remainder) :
    atNew + extra - atOld = remainder + extra := by linarith

-- Product rule for displacement weights before replacing one small factor.
theorem weighted_product (n : ℕ) (w : ℕ → ℝ) (L : ℝ)
    (h : ∀ i, 0 ≤ w i) (bound : ∀ i, w i ≤ L) :
    (∑ i ∈ Finset.range n, w i) ≤ n * L ∧
    0 ≤ ∑ i ∈ Finset.range n, w i := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [Finset.sum_range_succ, Nat.cast_succ]
    constructor
    · rw [add_mul, one_mul]
      exact add_le_add ih.1 (bound n)
    · exact add_nonneg ih.2 (h n)

theorem one_mark (n : ℕ) (a w : ℕ → ℝ) (L : ℝ)
    (hp : ∀ i, 0 ≤ a i * w i) (hb : ∀ i, a i * w i ≤ L) :
    (∑ i ∈ Finset.range n, a i * w i) ≤ n * L :=
  (weighted_product n (fun i => a i * w i) L hp hb).1

theorem factor_growth (d p : ℕ) :
    d+1 + 2*d + p*d = (p+3)*d + 1 := by ring

-- Polynomial loss is absorbed once the bracket raised to m is small.
theorem absorption (loss bracket upper : ℝ) (m : ℕ)
    (hl : 0 ≤ loss) (hb : 0 ≤ bracket) (hu : bracket ≤ upper) :
    loss * bracket ^ m ≤ loss * upper ^ m := by
  exact mul_le_mul_of_nonneg_left (pow_le_pow_left₀ hb hu m) hl

end ShellCost
