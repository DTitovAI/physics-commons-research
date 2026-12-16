import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring


namespace TwoArcs

-- Denominator clearance in the long-arc radial derivative.
theorem strictLong (a r s c D : ℝ) (ha : 0 < a) (hr : 0 < r)
    (h : r < a) (hc : 0 < c) (hd : 0 < D)
    (tri : c^2 + s^2 = 1) (rel : D^2 = r^2 - a^2*s^2) :
    D < a*c := by
  have e : (a*c)^2-D^2=a^2-r^2 := by
    rw [rel, mul_pow]
    rw [show c^2 = 1-s^2 by linarith]
    ring
  have pos : 0 < a^2-r^2 := by nlinarith
  nlinarith [mul_pos ha hc]

-- Numerators after removing the common 2 s^2 denominator.
theorem difference (c D s m : ℝ) (tr : c^2+s^2=1) :
    (D*(c^2-m^2*s^2)-s^2*c)*(c-D) -
    (-D*(c^2-m^2*s^2)-s^2*c)*(c+D)
    = 2*D*c*(1-m^2*s^2) := by
  rw [show c^2 = 1-s^2 by linarith]
  ring

theorem survives (D c m s : ℝ) (h : 1 < m*s) (d : 0 < D) (k : 0 < c) :
    2*D*c*(1-m^2*s^2)<0 := by
  have hh : 1 < (m*s)^2 := by nlinarith
  rw [mul_pow] at hh
  exact mul_neg_of_pos_of_neg (mul_pos (by linarith) k) (by linarith)

-- A pure power at the stated weight suffices to kill each variable.
theorem allPowers {F : Type} [Field F] (z : F) (a : z^18=0 ∨ z^12=0 ∨ z^9=0 ∨ z^8=0 ∨
    z^6=0 ∨ z^5=0 ∨ z^4=0) : z=0 := by
  by_contra h
  rcases a with t|t|t|t|t|t|t <;> exact pow_ne_zero _ h t
end TwoArcs
