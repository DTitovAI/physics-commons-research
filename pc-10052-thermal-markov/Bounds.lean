import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace SpinChain

inductive Walk : Nat → Nat → Nat → Prop where
  | empty (i : Nat) : Walk i i 0
  | edge {i j k r : Nat} : Walk i j r → k ≤ j + 1 → j ≤ k + 1 → Walk i k (r+1)

theorem span {i j r : Nat} (w : Walk i j r) : j ≤ i+r ∧ i ≤ j+r := by
  induction w with
  | empty => omega
  | edge _ _ _ ih => omega

theorem closed_length {n r s : Nat} (w : Walk 1 n r) (v : Walk n 1 s) :
    2*(n-1) ≤ r+s := by
  have h := span w
  have g := span v
  omega

/-- Cleared denominators for lambda = l^2, mu = m^2. -/
theorem split (l m : ℝ) :
    l^2*(l+m) = l*m*(l+m) + l*(l^2-m^2) := by ring

theorem ratio (r : ℝ) (h : r ≤ 6/63) :
    3*r ≤ (6/19)*(1-r) ∧ 6/19 < (1:ℝ)/2 := by
  constructor <;> linarith

theorem time_cost (n b p : ℝ) (a : 3 ≤ n) (c : 0 ≤ b)
    (d : b ≤ 1/4) (e : p ≤ 22/7) :
    p*n/2 + 4*b + b^2*n ≤ 3*n := by
  have hn : 0 ≤ n := by linarith
  have hb : b^2 ≤ 1/16 := by nlinarith
  nlinarith [mul_le_mul_of_nonneg_right hb hn, mul_le_mul_of_nonneg_right e hn]

theorem witness (e t b n : ℝ) (a : 0 ≤ e) (c : 0 ≤ b)
    (d : 2 ≤ 48*t*e) (h : t*b ≤ 3*n) : b ≤ 72*n*e := by
  nlinarith [mul_le_mul_of_nonneg_right d c, mul_le_mul_of_nonneg_right h a]

end SpinChain
