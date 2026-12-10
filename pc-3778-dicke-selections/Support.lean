import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith

namespace DickeSelection

/-- Two adjacent weights occur on every proper nonempty patch of an interior
    two-colour occupation. The expression k-(N-m) is truncated subtraction. -/
theorem adjacent_weights (N m k : ℕ) (hm : 0 < m) (hmN : m < N)
    (hk : 0 < k) (hkN : k < N) :
    ∃ a, a+1 ≤ m ∧ a+1 ≤ k ∧ k-a ≤ N-m ∧ k-(a+1) ≤ N-m := by
  refine ⟨k-(N-m), ?_, ?_, ?_, ?_⟩ <;> omega

/-- Adjacent Bernstein coefficients of the centered number operator cannot
    both vanish, in the cross-multiplied normalization. -/
theorem adjacent_coefficients (N m k a : ℝ) (hN : 0 < N) :
    ¬ (N*a-k*m=0 ∧ N*(a+1)-k*m=0) := by
  rintro ⟨h₁,h₂⟩
  nlinarith

end DickeSelection

#print axioms DickeSelection.adjacent_weights
#print axioms DickeSelection.adjacent_coefficients
