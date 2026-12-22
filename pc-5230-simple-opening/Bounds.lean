import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/- Supporting finite lemmas for the written argument. -/
namespace ChargeWinding

-- The two trace ratios determine k and H by cross multiplication.
theorem recover (k h j r : ℝ)
    (kh : 0 < k) (hh : 0 < h) (hj : 0 < j) (hr : 0 < r)
    (A : (k+1)*h*(j+r) = (j+1)*r*(k+h))
    (T : k*h*(j+r) = j*r*(k+h)) : k = j ∧ h = r := by
  have aux : h*(j+r) = r*(k+h) := by linarith
  have eq : (k-j) * (h*(j+r)) = 0 := by
    linear_combination T - j * aux
  have pos := mul_pos hh (add_pos hj hr)
  have same := sub_eq_zero.mp ((mul_eq_zero.mp eq).resolve_right (ne_of_gt pos))
  subst j
  have eq' : (h-r) * k = 0 := by linarith
  exact ⟨rfl, sub_eq_zero.mp ((mul_eq_zero.mp eq').resolve_right (ne_of_gt kh))⟩

-- Two reflected mark tests force sign differences to vanish.
theorem two_marks (k : ℕ) (v : ℕ → ℤ) (z : v 0 = 0) (w : v (k+1) = 0)
    (a : ∀ i ≤ k, v i + v (k-i) = 0)
    (b : ∀ i ≤ k, v (i+1) + v (k-i+1) = 0)
    (i : ℕ) (hi : i ≤ k) : v i = 0 := by
  induction i using Nat.strong_induction_on with
  | h i ih =>
    cases i with
    | zero => exact z
    | succ i =>
      cases i with
      | zero =>
        have d := b 0 (Nat.zero_le k)
        rw [Nat.sub_zero, w, add_zero] at d
        exact d
      | succ i =>
        have l := ih i (by omega) (by omega)
        have f := a i (by omega)
        have g := b (i+1) (by omega)
        rw [show k-(i+1)+1 = k-i by omega] at g
        omega

-- A nonnegative homogeneous sum of squares with no t^2 term
-- cannot retain a mixed term.
theorem no_cross (p q : ℝ) (h : ∀ t : ℝ, 0 ≤ p*t+q) : p=0 := by
  by_contra hp
  have g := h ((-q-1)/p)
  rw [mul_div_cancel₀ _ hp] at g
  linarith

theorem high_block (f : ℝ) (hf : 2 ≤ f) :
    5*f ≤ 20*(f-1)-17*f/4-1/2 := by linarith

theorem positive_tail (D a S R L : ℝ) (eq : 2*D = -(L-1)*a/2 - S)
    (ha : 0 ≤ a) (hl : 1 ≤ L) (hs : -(L-1)*R ≤ S) :
    D ≤ (L-1)*R/2 := by
  linarith [mul_nonneg (sub_nonneg.mpr hl) ha]

end ChargeWinding
