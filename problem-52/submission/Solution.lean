import Atomic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum

open MeasureTheory AtomicConvexity

/-- The zero-point control statement uses only the signs of the form terms. -/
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

namespace TwoElectronConvexity

noncomputable def margin (t : ℝ) : ℝ :=
  185/128 - Real.sqrt 2 + (7/4 - 3*Real.sqrt 2/4)*t + (3/8)*t^2

/-- Combine the energy estimates established analytically in the written proof. -/
theorem from_energy_bounds (z e₂ e₃ : ℝ)
    (two : e₂ ≤ -(z-5/16)^2)
    (three : -(1/2+(3*z-2)*Real.sqrt 2/4)^2 ≤ e₃) :
    margin (z-2) ≤ -z^2/2+e₃-2*e₂ := by
  calc
    _ = -z^2/2-(1/2+(3*z-2)*Real.sqrt 2/4)^2+2*(z-5/16)^2 := by
      unfold margin
      ring_nf
      norm_num [Real.sq_sqrt]
      ring
    _ ≤ _ := by linarith

theorem uniform_positive_margin (t : ℝ) (ht : 0 ≤ t) : (3109:ℝ)/100000 < margin t := by
  have radical : Real.sqrt (2:ℝ) < 70711/50000 :=
    (Real.sqrt_lt' (by norm_num)).mpr (by norm_num)
  have slope : (0:ℝ) ≤ 7/4 - 3*Real.sqrt 2/4 := by linarith
  unfold margin
  nlinarith [mul_nonneg slope ht, sq_nonneg t]

end TwoElectronConvexity
