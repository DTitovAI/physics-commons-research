import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum

namespace Towers

theorem mixed_difference {V : Type} [AddCommGroup V] (a b c d : V)
    (h : a-b-c+d = 0) (hb : b = 0) (hc : c = 0) (hd : d = 0) :
    a = 0 := by simpa [hb,hc,hd] using h

-- A class killed by both endpoint powers has a low-degree leading remainder.
theorem joint_bound (a b s M : ℕ) (ha : a < M) (hb : b < M)
    (hs : s ≤ 1) : a+b+s < 2*M+2 := by omega

theorem on_stable_kernel {V : Type} [Zero V] (f : V → V) (q : ℕ)
    (closed : ∀ t, (f^[q+1]) t = 0 → (f^[q]) t = 0)
    (t : V) (p : ℕ) (h : (f^[q+p]) t = 0) : (f^[q]) t = 0 := by
  induction p generalizing t with
  | zero => exact h
  | succ n ih =>
    have y : (f^[q+n]) (f t) = 0 := by
      rw [Nat.add_succ, Function.iterate_succ_apply] at h
      exact h
    apply closed
    rw [Function.iterate_succ_apply]
    exact ih _ y

theorem paired_count (j : ℤ) :
    (j+1)^2+3*j^2+2*j*(j+1)-1 = 6*j^2+4*j := by ring

-- k = 2h+e, e is 0 or 1. Twice each coefficient count is
-- area plus 1 if both dimensions are odd.
theorem odd_width (k e : ℤ) :
    ((k+1)^2+(1-e))+3*(k^2+e)+2*k*(k+1)-2*(k+e)-2 =
    2*(3*k^2+k) := by ring

theorem even_width (k e : ℤ) :
    3*(k^2+e)+((k-1)^2+(1-e))+2*k*(k-1)-2 =
    2*(3*k^2-2*k+e) := by ring

theorem eigenvalue_count (k : ℕ) (hk : 1 ≤ k) :
    1 ≤ 6*k*k+4*k := by nlinarith

end Towers
