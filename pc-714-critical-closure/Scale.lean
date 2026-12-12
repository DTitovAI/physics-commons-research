import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/- Auxiliary real and rational algebra for the critical-scale construction.
   An array is a Fourier coefficient on the two-dimensional cell.
   The finite formulas below do not formalize any continuum estimate. -/
noncomputable section
namespace CriticalCell

def one (i j : ℤ) : ℝ := if i=0 ∧ j=0 then 1 else 0

def side (i j : ℤ) : ℝ :=
  if (i=1 ∨ i= -1) ∧ (j=1 ∨ j= -1) then -(j:ℝ)/4 else 0

def adv (z : ℝ) (u : ℤ → ℤ → ℝ) (i j : ℤ) : ℝ :=
  (i:ℝ)/2*(u i (j-1) - u i (j+1)) +
  ((j:ℝ)+z)/2*(u (i-1) j-u (i+1) j)

def a2 (z : ℝ) : ℝ := adv z (adv z one) 0 0/2
def b2 (z : ℝ) : ℝ := adv z (adv z side) 0 0/2
def b4 (z : ℝ) : ℝ := adv z (adv z (adv z (adv z side))) 0 0/24

set_option maxHeartbeats 4000000 in
theorem first_envelope (z : ℝ) : a2 z = -z^2/4 := by
  norm_num [a2, adv, one]
  ring

set_option maxHeartbeats 4000000 in
theorem side_second (z : ℝ) : b2 z = -z/8 := by
  norm_num [b2, adv, side]
  ring

set_option maxHeartbeats 8000000 in
theorem side_fourth (z : ℝ) : b4 z = z/96 + z^3/64 := by
  norm_num [b4, adv, side]
  ring

theorem fourth_polynomial (z : ℝ) :
    4*(b4 z + a2 z*b2 z) = z*(1/24 + 3*z^2/16) := by
  rw [first_envelope, side_second, side_fourth]
  ring

theorem fourth_sign (z : ℝ) (hz : 0 < z) :
    0 < 4*(b4 z + a2 z*b2 z) := by
  rw [fourth_polynomial]
  exact mul_pos hz (by nlinarith [sq_nonneg z])

def mark (f : ℝ → ℝ) : ℝ :=
  (f (-1) - 4*f (-1/2) + 6*f 0 - 4*f (1/2) + f 1)/16

theorem cancel_cubic (a b c d : ℝ) :
    mark (fun r => a+b*r+c*r^2+d*r^3) = 0 := by
  unfold mark
  ring

theorem detect_fourth : mark (fun r => r^4) = 3/32 := by
  norm_num [mark]

theorem normalized_eight :
    4^2 * mark (fun r => r^4) * 8 *
      (4*(b4 (1/8) + a2 (1/8)*b2 (1/8))) = 137/2048 := by
  rw [fourth_polynomial, detect_fourth]
  norm_num

theorem observation_gap (x y a d : ℝ) (h : d ≤ x-y) :
    d/2 ≤ |x-a| ∨ d/2 ≤ |y-a| := by
  by_cases hx : d/2 ≤ |x-a|
  · exact Or.inl hx
  · right
    linarith [le_abs_self (x-a),neg_le_abs (y-a)]

theorem cubic_increment (a b c d : ℝ) :
    (b-a)^2*(d-c)=b^2*d-b^2*c-2*a*b*d+2*a*b*c+a^2*d-a^2*c := by
  ring

theorem time_power :
    ((1:ℝ)+1/3)/(1-1/3)=2 ∧ (1:ℝ)/(1+1/3)=3/4 ∧
    ((1:ℝ)/3)/(3/2+1/3)/(1-1/3)=3/11 := by norm_num

#print axioms first_envelope
#print axioms side_second
#print axioms side_fourth
#print axioms fourth_polynomial
#print axioms fourth_sign
#print axioms cancel_cubic
#print axioms detect_fourth
#print axioms normalized_eight
#print axioms observation_gap
#print axioms cubic_increment
#print axioms time_power
end CriticalCell
