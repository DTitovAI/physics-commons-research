import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace Shares

-- The elementary reciprocal inequality after multiplication by S>0.
theorem share (s : Rat) : (2-s)*s ≤ 1 := by
  linarith [sq_nonneg (1-s)]

-- Support separation for a fixed label after summing the pair bounds.
theorem comparison (pos neg overlap : Rat) (h : overlap ≤ pos + neg) :
    pos-neg ≤ 2*pos-overlap := by
  linarith

-- From lost absolute mass to the desired pair estimate.
theorem near (loss total s L : Rat)
    (hs : s ≤ 1) (hm : 0 ≤ total) (hl : 262144 ≤ L)
    (h : L*(1-s)*total ≤ (192*1344)*loss) :
    total-loss ≤ s*total := by
  have t := mul_nonneg (sub_nonneg.mpr hs) hm
  have b := mul_le_mul_of_nonneg_right hl t
  linarith

theorem qubit (loss total s L : Rat)
    (hs : s ≤ 1) (hm : 0 ≤ total) (hl : 10752 ≤ L)
    (h : L*(1-s)*total ≤ (16*672)*loss) :
    total-loss ≤ s*total := by
  have b := mul_le_mul_of_nonneg_right hl (mul_nonneg (sub_nonneg.mpr hs) hm)
  linarith

-- Conditional means of the initial and added energies in the small-step limit.
theorem retained (p a : Rat) :
    a*(2*(1-(2*p-1)^2) + (1-(2*p-1))^2) = 2*a*(2*(1-p))*(1+p) ∧
    a*(1-(2*p-1))^2 = 2*a*(2*(1-p))*(1-p) := by
  constructor <;> ring

-- Sum of the survival weights from an initial draw and an update.
theorem mixture (r q : Rat) : (1-r)*q + r*q = q := by ring

end Shares
