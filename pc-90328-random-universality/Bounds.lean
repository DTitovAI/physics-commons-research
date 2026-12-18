import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace BlockCount

variable {F : Type*} [Field F] [LinearOrder F] [IsStrictOrderedRing F]

-- The recurrence for symmetric invertibility preserves the product bound.
theorem pivot_step (hprev hprev2 lower q : F)
    (hl : lower ≤ hprev) (hl2 : lower ≤ hprev2) (hq : 0 ≤ 1-2*q) :
    lower*(1-q) ≤ hprev/2 + (1-2*q)*hprev2/2 := by
  linarith only [hl, mul_le_mul_of_nonneg_left hl2 hq]

-- Conditional second moment with the exact (possibly unequal) marginal means.
theorem relative_variance (m e bad V : F)
    (hm : 0 < m)
    (hv : V ≤ m + (1+e)*m^2 + bad*m^2 - m^2) :
    V / m^2 ≤ 1/m + e + bad := by
  apply (div_le_iff₀ (pow_pos hm 2)).mpr
  have h : (1/m)*m^2 = m := by
    rw [pow_two, ← mul_assoc, div_mul_cancel₀ 1 hm.ne', one_mul]
  rw [add_mul,add_mul,h]
  linarith only [hv]

-- A term for j flagged exposures uses at most 3uj extra bits before the hj gain.
theorem flag_budget (u j h a b : Int) (ha : a ≤ u*j) (hb : b ≤ u*j) :
    a+b+(u-h)*j ≤ (3*u-h)*j := by
  linarith only [ha,hb]

theorem block_slack (r : Int) :
    2 * (r*(r*r*r)) - (r*r)*(r*r-1) = r^4 + r^2 := by
  ring

end BlockCount
