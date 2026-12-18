import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/- Scalar steps in the signature and spectral tests. -/
namespace SpectralCuts

theorem negative_count (pos neg : ℤ) :
    (pos+neg)-(pos-neg) = 2*neg := by ring

theorem strict_cell (e penalty loss : ℝ) (h : e*penalty < loss^2) :
    -loss^2 + e*penalty < 0 := by linarith

theorem count_recovery (Q M K E : ℝ) (q : 0 < Q)
    (enough : 2*K*M < Q) (bound : E*Q ≤ K*M) :
    E < 1/2 := by
  apply lt_of_mul_lt_mul_right _ q.le
  nlinarith

theorem unique_rounded (E a b : ℝ)
    (close : E - a < 1/2) (close' : b-E < 1/2) :
    b-a < 1 := by linarith

theorem loss_after_shift (mu e k c : ℝ)
    (h : mu + e < 0) (pos : 0 < 1 + k*e)
    (eq : c*(1+k*e) = mu+e) : c < 0 := by
  apply lt_of_mul_lt_mul_right _ pos.le
  linarith

theorem rank_family (N t : ℝ) (h : 0 < N) :
    (1-t)/N ≥ t/2 ↔ t*(N+2) ≤ 2 := by
  change t/2 ≤ (1-t)/N ↔ _
  rw [le_div_iff₀ h]
  constructor <;> intro e <;> nlinarith

end SpectralCuts
