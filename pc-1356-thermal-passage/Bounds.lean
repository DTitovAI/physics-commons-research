import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

-- Elementary consequences only. No formalization of the interacting process.
namespace FirstPassage

theorem ordered (hotFail coolFail jointFail : ℝ)
    (h : hotFail ≤ 1/100000) (c : coolFail ≤ 9/1000)
    (unionBound : jointFail ≤ hotFail + coolFail) :
    99/100 < 1-jointFail := by
  linarith

theorem sourceUnion (a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    0 ≤ a+b-(a+(1-a)*b) ∧ a+b-(a+(1-a)*b) ≤ (a+b)^2/4 := by
  constructor
  · nlinarith [mul_nonneg ha hb]
  · nlinarith [sq_nonneg (a-b)]

theorem meanMismatch (q r p s C : ℝ)
    (bound : p-q ≤ r*s) (near : s ≤ 4*r) (pos : 0 ≤ r)
    (bad : C = p-q) : C ≤ 4*r^2 := by
  nlinarith [mul_le_mul_of_nonneg_left near pos]

theorem hotSide (a b : ℝ) (h : a < b) (u : b ≤ 8/3) :
    a < b ∧ 2*b ≤ 16-4*b ∧ 2*a < 16-4*a := by
  constructor
  · exact h
  constructor <;> linarith

theorem coolerSide (a b : ℝ) (h : a < b) (u : 8/3 ≤ a) :
    16-4*b < 16-4*a ∧ 16-4*a ≤ 2*a := by
  constructor <;> linarith

theorem crossoverMinimum (x : ℝ) (pos : 0 < x) :
    3*x ≤ 2+x^3 := by
  nlinarith [mul_nonneg (sq_nonneg (x-1)) (show 0 ≤ x+2 by linarith)]

end FirstPassage
