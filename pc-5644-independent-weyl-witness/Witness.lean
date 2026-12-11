import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum

namespace RandomizedWitness

/-- A match contains at least the event where both independent shifts vanish. -/
theorem match_lower {ι : Type*} [Fintype ι] [DecidableEq ι]
    (e : ι) (h g : ι → ℝ) (nonh : ∀ i, 0 ≤ h i) (nong : ∀ i, 0 ≤ g i)
    (a b : ℝ) (b0 : 0 ≤ b) (ha : a ≤ h e) (hb : b ≤ g e) :
    a*b ≤ ∑ i, h i*g i := by
  exact (mul_le_mul ha hb b0 (nonh e)).trans
    (Finset.single_le_sum (fun i _ => mul_nonneg (nonh i) (nong i)) (Finset.mem_univ e))

/-- Strict witness thresholds at the reported 61-level operating point. -/
theorem sixty_levels :
    (1 + (59:ℚ)/61 < 2*(1-7/1000)^2) ∧
    (2*(1-(7:ℚ)/1000)^2 < 1 + 60/61) := by norm_num

theorem raw_perfect_match_necessary (d eps p q t : ℝ) (hp : 1-p ≤ d*eps)
    (hq : 1-q ≤ d*eps) (overlap : p+q ≤ 1+t) : 1-t ≤ 2*d*eps := by
  linarith

end RandomizedWitness
