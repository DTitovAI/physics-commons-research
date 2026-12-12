import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Auxiliary real inequalities for the two prediction questions.
   This file does not formalize the PDE, probability or analytic constructions. -/
namespace FlowObservations

theorem defect_bound (a d e : ℝ) (ha : 0 ≤ a) (hd : 0 ≤ d)
    (h : a + 2*d ≤ 2*e) :
    |a/2+d-e/2| ≤ e/2 := by
  rw [abs_le]
  constructor <;> linarith

theorem clip_identity (m y : ℝ) (h : y=3/2) :
    9-6*y+m=m := by linarith

theorem harmonic (x : ℝ) (hx : 0 ≤ x) :
    x*(6*x-x^2) ≤ 9*x := by
  nlinarith [mul_nonneg hx (sq_nonneg (x-3))]

theorem clip_harmonics (x y z : ℝ) (h : x+y+z=3)
    (hx : 0 ≤ x) (hy : 0 ≤ y) (hz : 0 ≤ z) :
    16*(x*(6*x-x^2)+y*(6*y-y^2)+z*(6*z-z^2))/32 ≤ 27/2 := by
  linarith [harmonic x hx, harmonic y hy, harmonic z hz]

theorem rule_perturbation (x y c d : ℝ) :
    (c*(27/2-4*x)+d)-(c*(27/2-4*y)+d) = 4*c*(y-x) := by ring

theorem paired_edge (g h a b j k e : ℝ) :
    ((g+e*a-e^2*j)-(h-e*b-e^2*k))/2 =
    (g-h)/2+e*((a+b)/2)+e^2*((k-j)/2) := by ring

theorem centered_edge (g a j e : ℝ) :
    ((g+e*a-e^2*j)+(g-e*a-e^2*j))/2=g-e^2*j := by ring

theorem signed_mixture (a b p q m : ℝ) :
    (a+p)/(1+m)-(b+q)/(1+m) = ((a-b)+(p-q))/(1+m) := by
  rw [← sub_div]
  congr 1
  ring

theorem weighted_rate (p r : ℝ)
    (h : r ≤ (4*(27+139)+2+2+1)*p) : r ≤ 669*p := by
  linarith

theorem patch_error (d e z v : ℝ) (hd : d ≤ 9*e)
    (hz : z ≤ 14*d+e) (hv : v ≤ z) : v ≤ 127*e := by linarith

theorem transfer_error (a b c e K : ℝ)
    (ha : a ≤ 8*e) (hb : b ≤ 4*e) (hc : c ≤ (2+K*e)*4*e)
    (h : K*e=1) : a+b+c ≤ 24*e := by
  rw [h] at hc
  linarith

theorem band_centered (x y e : ℝ)
    (hx : x ≤ 4*e) (hy : y ≤ 4*e) : x+y ≤ 8*e := by linarith

theorem parity_energy (h k : ℝ) :
    ((h+2*k)^2/4-(h-2*k)^2/4)/2=h*k := by ring

theorem transfer_constants :
    ((13:ℝ)/10+(208/100)*(5/4))*(13/10)=507/100 ∧
    ((13:ℝ)/10+208/100)*(13/10)=4394/1000 := by norm_num

theorem scale_slack :
    ((1:ℝ)-2/512)*(999/1000)*(497/1000)*(9999/10000)/4 > 12/100 ∧
    ((283:ℝ)/1000)^2*(9999/10000)^2/2 > 4/100 := by norm_num

theorem forecast_gains (t : ℝ) (ht : 0 < t) (hb : t ≤ 1/512) :
    (121/10)*(507/100)*t^2 < 12/100*t ∧
    (139/10)*(4394/1000)*t^2 < 12/100*t := by
  have h := mul_le_mul_of_nonneg_right hb ht.le
  constructor <;> nlinarith

end FlowObservations

#print axioms FlowObservations.defect_bound
#print axioms FlowObservations.clip_identity
#print axioms FlowObservations.harmonic
#print axioms FlowObservations.clip_harmonics
#print axioms FlowObservations.rule_perturbation
#print axioms FlowObservations.paired_edge
#print axioms FlowObservations.centered_edge
#print axioms FlowObservations.signed_mixture
#print axioms FlowObservations.weighted_rate
#print axioms FlowObservations.patch_error
#print axioms FlowObservations.transfer_error
#print axioms FlowObservations.band_centered
#print axioms FlowObservations.parity_energy
#print axioms FlowObservations.transfer_constants
#print axioms FlowObservations.scale_slack
#print axioms FlowObservations.forecast_gains
