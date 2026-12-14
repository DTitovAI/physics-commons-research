import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity

/- Supplementary exact identities for the pulse.
   No formal claim about the partial differential equation. -/
namespace HorizontalPulse

theorem pairedGradient (t x y a b c s : ℝ) (ht : c^2 + s^2 = 1) :
    (x*c - t*a*s)*(y*c - t*b*s) + (x*s + t*a*c)*(y*s + t*b*c) =
    x*y + t^2*a*b := by
  calc
    _ = (c^2 + s^2)*(x*y+t^2*a*b) := by ring
    _ = _ := by rw [ht]; ring

theorem lift (a b d h x y : ℝ) :
    (h/2+a)*x^2 + (h/2+d)*y^2 +
      (h/2+b)*(x+y)^2/2 + (h/2-b)*(x-y)^2/2 =
    a*x^2+2*b*x*y+d*y^2+h*(x^2+y^2) := by ring

theorem stressSymbol (x y a b : ℝ) (h : x^2+y^2 ≠ 0) :
    let r := x^2+y^2
    let s := a*x+b*y
    let p := 2*a*x/r - s*x^2/r^2
    let q := (a*y+b*x)/r - s*x*y/r^2
    let w := 2*b*y/r - s*y^2/r^2
    p*x+q*y=a ∧ q*x+w*y=b := by
  dsimp only
  constructor <;> field_simp <;> ring

theorem verticalGain (x y z a b : ℝ) (h : z ≠ 0) :
    (z*(x*a+y*b)/(x^2+y^2+z^2))^2*z^2 ≤ (x^2+y^2)*(a^2+b^2) := by
  have hz : 0 < z^2 := sq_pos_of_ne_zero h
  have hd : 0 < x^2+y^2+z^2 := by positivity
  have hc : (x*a+y*b)^2 ≤ (x^2+y^2)*(a^2+b^2) := by
    nlinarith [sq_nonneg (x*b-y*a)]
  have he : (z^2)^2 ≤ (x^2+y^2+z^2)^2 := by
    apply pow_le_pow_left₀ hz.le
    nlinarith [sq_nonneg x,sq_nonneg y]
  refine le_trans ?_ hc
  rw [div_pow,div_mul_eq_mul_div,div_le_iff₀ (by positivity : 0 < (x^2+y^2+z^2)^2)]
  calc
    _ = (x*a+y*b)^2 * (z^2)^2 := by ring
    _ ≤ _ := mul_le_mul_of_nonneg_left he (sq_nonneg _)

theorem dilution (n : ℝ) (h : 0 < n) : n*(1/Real.sqrt n)^2=1 := by
  rw [div_pow,Real.sq_sqrt h.le]
  field_simp

theorem carrierMass (m : ℝ) (s : ℝ) :
    HasDerivAt (fun t : ℝ => 1 - Real.exp (-(2*m^2)*t))
        (2*m^2 * Real.exp (-(2*m^2)*s)) s := by
  have h := (((hasDerivAt_id' s).const_mul (-(2*m^2))).exp).const_sub 1
  convert h using 1
  ring

#print axioms pairedGradient
#print axioms lift
#print axioms stressSymbol
#print axioms verticalGain
#print axioms dilution
#print axioms carrierMass
end HorizontalPulse
