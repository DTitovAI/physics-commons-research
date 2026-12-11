import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

namespace SubdividedColours

def counts (q : ℤ) : ℕ → ℤ × ℤ
  | 0 => (1, 0)
  | n+1 =>
    let p := counts q n
    ((q-1)*p.2, p.1+(q-2)*p.2)

/-- Eigen-coordinates of the equal/unequal endpoint path-count recurrence. -/
theorem boundary_counts (q : ℤ) (n : ℕ) :
    (counts q n).1 + (q-1) * (counts q n).2 = (q-1)^n ∧
    (counts q n).1 - (counts q n).2 = (-1 : ℤ)^n := by
  induction n with
  | zero => simp [counts]
  | succ n ih =>
    rcases ih with ⟨ha, hb⟩
    constructor
    · change (q-1)*(counts q n).2 + (q-1)*((counts q n).1+(q-2)*(counts q n).2)
          = (q-1)^(n+1)
      rw [pow_succ, ← ha]
      ring
    · change (q-1)*(counts q n).2 - ((counts q n).1+(q-2)*(counts q n).2)
          = (-1 : ℤ)^(n+1)
      rw [pow_succ, ← hb]
      ring

/-- The sharp likelihood-ratio coefficient, after clearing positive denominators.
    Here r is the square root of the ratio of the extreme likelihoods
    and z is the likelihood mean after scaling the smaller endpoint to one. -/
theorem likelihood_tilt (r z : ℝ) (hr : 1 ≤ r) :
    (r^2-z)*(z-1)*(r+1) ≤ (r-1)*z*(r^2-1) := by
  have h := mul_nonneg (show 0 ≤ r+1 by linarith) (sq_nonneg (z-r))
  nlinarith only [h]

/-- Numbers used in the four-edge, degree-ten example. -/
theorem four_edge_examples :
    (10 : ℚ)*3/(2*(3-1)^4+(3-2)) = 10/11 ∧
    (10 : ℚ)*4/(2*(4-1)^4+(4-2)) = 10/41 := by norm_num

end SubdividedColours
