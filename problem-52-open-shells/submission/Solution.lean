import Atomic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum

open MeasureTheory AtomicConvexity

theorem atomic_baseline : AtomicConvexity.Baseline := by
  constructor
  · intro z
    simp [groundEnergy]
  · intro n u
    constructor
    · unfold kinetic
      apply mul_nonneg (by norm_num)
      exact Finset.sum_nonneg fun s _ ↦ Finset.sum_nonneg fun k _ ↦
        integral_nonneg fun x ↦ sq_nonneg _
    · unfold repulsion
      exact Finset.sum_nonneg fun s _ ↦ Finset.sum_nonneg fun i _ ↦
        Finset.sum_nonneg fun j _ ↦ integral_nonneg fun x ↦
          div_nonneg (sq_nonneg _) (Real.sqrt_nonneg _)

namespace OpenShellCurvature

/-- Combine analytic bounds on the three unrestricted energy infima.
    The Hamiltonian estimates supplying the hypotheses are in the written proof. -/
theorem from_bounds (z σ₀ σ₁ σ₂ p₀ p₁ p₂ e₀ e₁ e₂ k₀ k₂ : ℝ)
    (free : σ₀ + σ₂ = 2*σ₁)
    (left : -(σ₀*z^2) + p₀*z-k₀ ≤ e₀)
    (right : -(σ₂*z^2) + p₂*z-k₂ ≤ e₂)
    (middle : e₁ ≤ -(σ₁*z^2) + p₁*z) :
    (p₀+p₂-2*p₁)*z-k₀-k₂ ≤ e₀+e₂-2*e₁ := by
  have h := congrArg (fun t : ℝ => t*z^2) free
  nlinarith only [h, left, right, middle]

end OpenShellCurvature
