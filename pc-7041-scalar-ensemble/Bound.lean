import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace FrontierGap

-- Exact rational check of the worst endpoint in the finite certificate.
theorem leading (a b c : ℚ) (ha : a ≤ 345294851137286)
    (hb : 603249762623378 ≤ b) (hc : c ≤ 859665330423824) :
    1500000000000 < 2*b - a - c := by
  linarith

-- Constant and linear atomic costs cancel. Each of the three remainders
-- is bounded above or below in the needed direction after rescaling.
theorem sign (a b c scale t r2 r3 r4 : ℝ)
    (h : 4*t < 2*b - a - c) (h2 : r2 ≤ t) (h3 : -t ≤ r3) (h4 : r4 ≤ t) :
    (-scale+c+r2) + (-2*scale+a+r4) - 2*(-3*scale/2+b+r3) < 0 := by
  linarith

-- Resolve along the normalized first orbital. Orthogonal directions
-- are nonnegative, with equality for an occupied residual orbital.
theorem spectralSplit (q normSq projSq l : ℝ)
    (hl : 0 < l) (hn : projSq ≤ normSq)
    (hq : -l*projSq ≤ q) :
    -l*normSq ≤ q ∧ (projSq = 0 → 0 ≤ q) ∧ (q = -l*normSq → normSq = projSq) := by
  constructor
  · nlinarith
  constructor
  · intro h
    rw [h, mul_zero] at hq
    exact hq
  · intro h
    nlinarith

end FrontierGap
