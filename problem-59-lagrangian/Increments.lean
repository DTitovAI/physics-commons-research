import Mathlib.Analysis.Real.Pi.Bounds
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset

/- Algebra for the energy balance, frozen endpoint and frequency-band argument.
   The distributional equations and analytic estimates are in the written proof. -/
namespace CriticalPaths

theorem localBalance (u w b test grad pres visc diffusion defect : ℝ)
    (h : defect = u^2/2 * test + pres*u*grad + diffusion)
    (moment : u*w*test + u*b + pres*w*grad = visc)
    (transport : w^2/2*test + w*b = 0) :
    defect = -(u-w)*b + ((u-w)^2/2*test + pres*(u-w)*grad) + visc + diffusion := by
  linarith

theorem frozenEndpoint (v v' w w' : ℝ) :
    ((v-w)^2-(v-w')^2)/2 =
    ((v-w)^2-(v'-w')^2)/2+(v'-w')*(v'-v)-(v'-v)^2/2 := by
  ring

theorem positiveLag (D z a b : ℝ) (ha : 0 < a)
    (h : D ≤ a*z+b) (h' : b ≤ D/2) :
    D/(2*a) ≤ z := by
  apply (div_le_iff₀ (by positivity : 0 < 2*a)).mpr
  linarith

theorem bandMass (d s low mid high : ℝ)
    (h : d*s ≤ low + 4*mid + high)
    (e : low+high ≤ d*s/2) : d*s/8 ≤ mid := by linarith

theorem bandRemainder (d s total exceptional : ℝ)
    (a : d*s/8 ≤ total) (b : exceptional ≤ d*s/16) :
    d*s/16 ≤ total-exceptional := by linarith

open Finset
theorem exceptionalBudget {ι ρ : Type*} (bands : Finset ι) (cells : Finset ρ)
    (bad : ι → ρ → ℝ) (w : ρ → ℝ) (k : ℝ)
    (h : ∀ r ∈ cells, ∑ j ∈ bands, bad j r ≤ k)
    (hw : ∀ r ∈ cells, 0 ≤ w r) :
    ∑ j ∈ bands, ∑ r ∈ cells, bad j r*w r ≤ k * ∑ r ∈ cells, w r := by
  rw [sum_comm, mul_sum]
  apply sum_le_sum
  intro r hr
  rw [← sum_mul]
  exact mul_le_mul_of_nonneg_right (h r hr) (hw r hr)

theorem lightBand {ι : Type*} (bands : Finset ι) (mass : ι → ℝ) (b : ℝ)
    (h : ∑ j ∈ bands, mass j < (bands.card:ℝ)*b) :
    ∃ j ∈ bands, mass j < b := by
  by_contra contra
  have h' : ∑ _j ∈ bands, b ≤ ∑ j ∈ bands, mass j := by
    apply sum_le_sum
    intro j hj
    exact le_of_not_gt (fun hlt => contra ⟨j,hj,hlt⟩)
  rw [sum_const, nsmul_eq_mul] at h'
  linarith

#print axioms localBalance
#print axioms frozenEndpoint
#print axioms positiveLag
#print axioms bandMass
#print axioms bandRemainder
#print axioms exceptionalBudget
#print axioms lightBand
end CriticalPaths
