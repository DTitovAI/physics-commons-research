import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

/- Scalar and transition-level ingredients only. -/
namespace CommonMarks

-- Section 4. Bound the cost of the single-site replacement.
theorem insertion (e u v : ℝ) (hu : u ≤ e) (hv : v ≤ 2 * e) :
    u + v ≤ 3 * e := by linarith

-- Section 5. Arithmetic vs geometric symmetrization with signed tests.
theorem symm_error (a b z M : ℝ) (hz : |z| ≤ M) :
    |((a^2 + b^2)/2 - a*b)*z| ≤ ((a-b)^2/2)*M := by
  rw [show (a^2 + b^2)/2 - a*b = (a-b)^2/2 by ring, abs_mul,
      abs_of_nonneg (show 0 ≤ (a-b)^2/2 by positivity)]
  exact mul_le_mul_of_nonneg_left hz (by positivity)

theorem jump (u v f g : ℝ) :
    v*g - u*f = u*(g-f) + g*(v-u) := by ring

-- This is the limiting inequality after the logarithmic comparison.
theorem variance (m V z : ℝ) (hz : 0 < z) (h : z * V ≤ 2 * m) :
    V ≤ 2 * m / z := by
  apply (le_div_iff₀ hz).2
  simpa [mul_comm] using h

-- Section 6. Polarization of the error in the one-site Gibbs condition.
theorem local_test (w k f : ℝ) : (w^2 - k^2)*f = (w-k)*(w+k)*f := by ring

end CommonMarks
