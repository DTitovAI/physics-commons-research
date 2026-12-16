import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace Locality
variable {R : Type} [Ring R]
def J (a x : R) := a * x + x * a
def C (a b : R) := a * b - b * a

theorem doubleJordan (a b x : R) :
    J a (J b x) - J b (J a x) = C (C a b) x := by
  unfold J C
  noncomm_ring

theorem recoverLeft (a b x : R) :
    J (C a b) x + (J a (J b x) - J b (J a x)) =
      C a b * x + C a b * x := by
  rw [doubleJordan]
  unfold J C
  noncomm_ring

theorem oddPart (u x : R) (hu : u*u = 1) (h : x*u = -(u*x)) :
    C u (u*x) = x+x := by
  unfold C
  rw [← mul_assoc, hu, one_mul, mul_assoc, h, mul_neg, ← mul_assoc, hu,
    one_mul, sub_neg_eq_add]

theorem split (u v x : R) (hu : u*u = 1) :
    (x-u*x*u)+(x-u*x*u) + ((x+u*x*u)-v*(x+u*x*u)*v)
    + u * (u * ((x+u*x*u)+v*(x+u*x*u)*v)) = x+x+x+x := by
  rw [← mul_assoc u u, hu, one_mul]
  noncomm_ring

theorem sharpInverse (p : ℝ) (hp : p ≤ 1/2) :
    (1 - Real.sqrt (1 - 4*p*(1-p))) / 2 = p := by
  have H : 1 - 4*p*(1-p) = (1-2*p)^2 := by ring
  rw [H, Real.sqrt_sq (show 0 ≤ 1-2*p by linarith)]
  ring

theorem scalarBudget (b t : ℝ) (h : b ≤ t) (ht' : t ≤ 1/2) :
    4*b*(1-b) ≤ 4*t*(1-t) := by
  have h1 : 0 ≤ t-b := by linarith
  have h2 : 0 ≤ 1-t-b := by linarith
  nlinarith [mul_nonneg h1 h2]

#print axioms doubleJordan
#print axioms recoverLeft
#print axioms oddPart
#print axioms split
#print axioms sharpInverse
#print axioms scalarBudget
end Locality
