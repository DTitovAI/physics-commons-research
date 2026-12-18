import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace FlagCover

-- The two product factors in a leaf more often move in opposite directions.
theorem productBound (a b c d r : ℚ) (hb : 0 ≤ b) (hc : 0 ≤ c)
    (hcd : c ≤ d) (hab : a-b ≤ r) (hr : 0 ≤ r) :
    max (a*c-b*d) 0 ≤ r*c := by
  apply max_le
  · nlinarith [mul_nonneg hb (sub_nonneg.mpr hcd), mul_le_mul_of_nonneg_right hab hc]
  · exact mul_nonneg hr hc

-- Finite difference bound used to sum the leaf costs.
theorem powerStep (p q : ℚ) (hp : 0 ≤ p) (hq : 0 ≤ q) (h : q ≤ p) (n : ℕ) :
    p^(n+1) - q^(n+1) ≤ ((n:ℚ)+1) * (p-q) * p^n := by
  induction n with
  | zero => simp
  | succ n ih =>
    have hn : q^(n+1) ≤ p^(n+1) := pow_le_pow_left₀ hq h _
    have term := mul_le_mul_of_nonneg_left hn (sub_nonneg.mpr h)
    have step := mul_le_mul_of_nonneg_left ih hp
    rw [Nat.cast_succ]
    simp only [pow_succ] at step term ⊢
    nlinarith only [term, step]

theorem probe (u r : ℚ) (hu : u^2 = 1) :
    u * (u*r) = r := by
  calc
    _ = u^2*r := by ring
    _ = r := by rw [hu,one_mul]

theorem budget (n N d x : ℚ) (h : n ≤ N)
    (hd : 0 ≤ d) (hx : 0 ≤ x) (hcost : 2*N*d*x ≤ 1) :
    n*d*x ≤ 1/2 := by
  have h1 := mul_le_mul_of_nonneg_right h hd
  linarith [mul_le_mul_of_nonneg_right h1 hx]

end FlagCover
