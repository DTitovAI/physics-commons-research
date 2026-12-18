import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/- Scalar steps only. The Pauli decompositions and extremal argument are in proof.md. -/
namespace QubitWidth

theorem opposite_blocks (p q s t U V X : ℝ)
    (h : X + 2*U*V ≤ (p+t)*(q+s)) :
    (p-t-q+s)^2+2*(U-V)^2 ≤
    (p-t)^2+(q-s)^2 + 4*p*s + 4*q*t + 2*U^2+2*V^2-8*U*V-2*X := by
  nlinarith

theorem third_gap (q : ℝ) (l : (7:ℝ)/15 ≤ q) (u : q ≤ 1) :
    0 < (33*q/10)^2 -
      (7/10+2*q^2-q/2)*(3+3*q^2-3*q/5-(7/10+2*q^2-q/2)) := by
  have a : 0 ≤ q := by linarith
  have b : 0 ≤ q - 7/15 := by linarith
  have c : 0 ≤ q^2 - (7/15)^2 := by
    nlinarith
  have d : q^2 ≤ 1 := by nlinarith
  have e := mul_le_mul_of_nonneg_left d c
  have f := mul_le_mul_of_nonneg_right c (by linarith : (0:ℝ) ≤ (7/15)^2)
  have g := mul_nonneg b (sq_nonneg q)
  nlinarith

theorem site_four (q P : ℝ)
    (l : (250:ℝ)/19*q^2 ≤ P)
    (u : 2*P ≤ 9/5+43/5*q^2-8*q) :
    q < 1/6 := by
  by_contra h
  have t : 1/6 ≤ q := le_of_not_gt h
  nlinarith

theorem layers_four (S A B C : ℝ) (lo : 21 ≤ S)
    (h : 4*S+2*(3*A+2*B+C) ≤ 84+20*A+8/3*B) :
    4/3*B+2*C ≤ 14*A := by
  linarith

theorem middle_term (x y : ℝ) (hx : 0 ≤ x) (h : 2*x/3+y ≤ 7) :
    x*y/3 ≤ 49/8 := by
  nlinarith [sq_nonneg (4*x-21), mul_le_mul_of_nonneg_left h hx]

theorem recurrence (b s : ℝ) (hb : 3 ≤ b) (hs : 3*b < s) :
    2*b*(b+1) ≤ (s-1)^2 := by
  nlinarith [sq_nonneg (b-3),mul_nonneg (show 0 ≤ s-3*b by linarith)
    (show 0 ≤ s+3*b-2 by linarith)]

end QubitWidth
