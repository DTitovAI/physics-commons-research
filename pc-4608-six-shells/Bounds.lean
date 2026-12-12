import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/- Auxiliary algebra only. No formalization of the stochastic PDE. -/
namespace LowShells

theorem shifted_identity (v t e a r l h z : ℝ)
    (H : (1-e)*(a-r) = l+h)
    (H' : z = -(10*v*t)*((1-e)*(a-r))) :
    (1+10*v*t)*(1-e)*(a-r) = l-z+h := by
  rw [H']
  linarith

theorem threshold (v t e a r beta : ℝ)
    (h : beta*e ≤ (1+10*v*t)*(1-e)*(a-r))
    (hv : 0 ≤ v) (ht : 0 ≤ t) (hb : 0 < beta)
    (he : 0 < e) (he' : e < 1) : r < a := by
  have q : 0 < 1+10*v*t := by nlinarith
  by_contra! ha
  have hu := mul_nonpos_of_nonneg_of_nonpos
      (mul_pos q (sub_pos.mpr he')).le (sub_nonpos.mpr ha)
  nlinarith [mul_pos hb he]

theorem equalized (p d t : ℝ)
    (ht : t*(p/4+d/5) = p+d) :
    (t/4-1)*p=(1-t/5)*d := by linarith

theorem balance_interval (x e y b w q : ℝ)
    (h0 : b*(x-e) ≤ y) (h1 : y ≤ b*(x-e)+q*(x-w*(x-e)))
    (hb : 0 < b) (hd : 0 < b-w*q) :
    x-y/b ≤ e ∧ e ≤ x-(y-q*x)/(b-w*q) := by
  constructor
  · rw [sub_le_comm, le_div_iff₀ hb]
    linarith
  · rw [le_sub_comm, div_le_iff₀ hd]
    linarith

theorem exterior (z e s m : ℝ)
    (h : |z-e| ≤ m*s) (hm : 0 ≤ m) (he : s ≤ e) (ht : m < 1) :
    z/(1+m) ≤ e ∧ e ≤ z/(1-m) := by
  have hh := abs_le.mp (h.trans (mul_le_mul_of_nonneg_left he hm))
  constructor
  · rw [div_le_iff₀ (show 0 < 1+m by linarith)]
    linarith [hh.2]
  · rw [le_div_iff₀ (show 0 < 1-m by linarith)]
    linarith [hh.1]

end LowShells
