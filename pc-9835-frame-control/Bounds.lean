import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

/- Scalar checks for the collision certificate. Identities involving
   denominators are written after clearing the positive factors. -/
namespace CollisionCertificate

theorem rotatedPair (a b : ℝ) :
    ((a+b)^4+(a-b)^4)/4 = (a^4+b^4)/2 + 3*a^2*b^2 := by ring

theorem rotationStep (d M : ℝ) :
    4*(d^2-1)*M - d^2*(M-1) + 3*(d^2-d*M) =
      (4*(d^2-1)-d*(d+3))*M + 4*d^2 := by ring

theorem cliffordVariance (d M : ℝ) :
    (M-1)*(d+1)*(d+2) + 2*((d^2+d*M)/2-2*d-M+2)*(d+1)
      - (d-1)^2*(d+2) = 2*d*((d+1)*M-2*d) := by ring

theorem concentrationStep (jp jq s l mu a v : ℝ)
    (h : 4*v^2 ≤ jp+jq-2*s) (hscore : l ≤ s)
    (hgood : (jp+jq)/2 ≤ mu+a) :
    v^2 ≤ (mu+a-l)/2 := by linarith

theorem clipCost (x b : ℝ) : 4*b*(x-b) ≤ x^2 := by
  nlinarith [sq_nonneg (x-2*b)]

theorem equalityLaw (v a mu : ℝ) (h : 3*a^2+v^2=mu) :
    ((1+3*a+v)*(1+3*a-v) + 3*(1-a+v)*(1-a-v))/4 - 1 =
    mu - 2*v^2 := by rw [← h]; ring

end CollisionCertificate
