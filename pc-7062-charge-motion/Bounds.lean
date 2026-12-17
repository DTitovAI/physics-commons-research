import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

/- Real scalar parts of the bond and compression estimates only. -/
namespace LocalCharges

theorem one_charge (a b t : ℝ) :
    (b-t*a)^2 - (1-t)*(b^2 - t*a^2) = t*(a-b)^2 := by ring

theorem two_charges (t : ℝ) (ht : 0 < t) :
    (1-t)^2 ≤ 1+t^2 := by nlinarith

theorem shift_step (p q w t : ℝ)
    (h : p ≤ t^2*q) (g : q ≤ w) : p ≤ t^2*w :=
  h.trans (mul_le_mul_of_nonneg_left g (sq_nonneg t))

theorem propagate_zero (p q a b : ℝ) (ha : 0 < a) (hp : 0 ≤ p) (hq : 0 ≤ q)
    (lo : a*p ≤ q) (hi : q ≤ b*p) : p = 0 ↔ q = 0 := by
  constructor
  · intro z
    rw [z, mul_zero] at hi
    exact le_antisymm hi hq
  · intro z
    rw [z] at lo
    by_contra ne
    exact (not_lt_of_ge lo) (mul_pos ha (lt_of_le_of_ne hp (Ne.symm ne)))

theorem normalize (d e g t w : ℝ) (ht : 0 ≤ t)
    (he : e ≤ 2*w) (hd : d ≤ 2*t*e) (hg : g ≤ 2*d) : g ≤ 8*t*w := by
  nlinarith [mul_le_mul_of_nonneg_left he ht]
end LocalCharges
