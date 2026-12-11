import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

namespace PEPSBoundary

/-- Cancellation on an internal edge when the two local factors are expanded. -/
theorem edge_contraction {ι : Type*} [Fintype ι] (u v : ι → ℝ) (a b : ℝ)
    (hu : ∑ i, u i = 0) (hv : ∑ i, v i = 0)
    (huv : ∑ i, u i * v i = 0) :
    (∑ i, (1 + a * u i) * (1 + b * v i)) = (Fintype.card ι : ℝ) := by
  have term (i : ι) : (1 + a*u i)*(1+b*v i) =
      1 + a*u i + b*v i + (a*b)*(u i*v i) := by ring
  simp_rw [term, Finset.sum_add_distrib, ← Finset.mul_sum]
  simp [hu,hv,huv]

/-- The scalar Kantorovich estimate used to bound a two-site line angle. -/
theorem moment_angle (l h average second : ℝ)
    (hl : 0 ≤ l) (hh : 0 ≤ h)
    (hs : second ≤ (l+h)*average-l*h) :
    (4*l*h)*second ≤ (l+h)^2 * average^2 := by
  have key := mul_le_mul_of_nonneg_left hs (show 0 ≤ 4*l*h by positivity)
  nlinarith [sq_nonneg ((l+h)*average - 2*l*h)]

/-- If all three products of the nonstationary and stationary parts vanish
    and the stationary part is idempotent, two matrix steps erase the input. -/
theorem two_step_reset {R : Type*} [Ring R] (p n : R)
    (hpp : p*p=p) (hpn : p*n=0) (hnp : n*p=0) (hnn : n*n=0) :
    (p+n)^2=p := by
  rw [pow_two, add_mul, mul_add, mul_add, hpp, hpn, hnp, hnn]
  simp

end PEPSBoundary
