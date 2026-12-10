import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity

namespace SpinTwoGap

/-- The scalar step in the weighted finite-size argument, evaluated on a
positive-energy eigenvector. The operator estimates are separate hypotheses. -/
theorem periodic_lower (E X : ℝ) (hE : 0 < E)
    (lo : 80*(2359/500:ℝ)*E ≤ X) (hi : X ≤ 984*E^2 + 120*E) :
    (1609/6150:ℝ) ≤ E := by
  by_contra! h
  have hprod := mul_pos hE (sub_pos.mpr h)
  nlinarith

/-- Exact finite-even-size sign of the nearest-pair singlet energy correction. -/
theorem singlet_energy (a b : ℝ) (ha : 0 < a) (hb : 0 < b) :
    9*(-1/2-12*a/5-10*b)/(1+3*a+5*b) < -9/2 := by
  apply (div_lt_iff₀ (by positivity : (0:ℝ) < 1+3*a+5*b)).mpr
  linarith

/-- Width of the compressed perturbation from the two trial energy estimates. -/
theorem first_order_width (L hi lo : ℝ) (hu : -4*L+2 ≤ hi)
    (hl : lo < -(9/2)*L) : L/2+2 < hi-lo := by linarith

end SpinTwoGap

#print axioms SpinTwoGap.periodic_lower
#print axioms SpinTwoGap.singlet_energy
#print axioms SpinTwoGap.first_order_width
