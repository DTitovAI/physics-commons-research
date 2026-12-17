import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace SignedTransfer

-- Six orders after clearing the three resolvent denominators.
theorem triad (a b c K : ℝ) :
    (a-b)*c*(1+K*a)*(1+K*b) +
    (b-c)*a*(1+K*b)*(1+K*c) +
    (c-a)*b*(1+K*c)*(1+K*a) =
    K*(a-b)*(b-c)*(c-a) := by ring

theorem high_difference (p q L : ℝ) (h : q^2 = p^2 + L) :
    (q-p)*(p+q) = L := by nlinarith

-- K and 1 bracket the ratio of the two denominators.
theorem denominator (x K : ℝ) (hx : 0 ≤ x) (h : 1 ≤ K) :
    1+x ≤ 1+K*x ∧ 1+K*x ≤ K*(1+x) := by
  constructor <;> nlinarith

theorem bias_low (x c t : ℝ) (hx : 0 ≤ x) (hx' : x ≤ 1)
    (hc : 0 ≤ c) (ht : 0 ≤ t) (ht' : t ≤ x) :
    x*(1+c*t) ≤ (1+c)*(x+c*t) ∧ x+c*t ≤ (1+c)*x := by
  have ha : x*(c*t) ≤ c*t := by nlinarith [mul_nonneg hc ht]
  constructor
  · nlinarith [mul_nonneg hc hx, mul_nonneg hc (mul_nonneg hc ht)]
  · nlinarith

theorem cube_diff (x y : ℝ) :
    x^3 - y^3 = (x-y)*x^2+(x-y)*x*y+(x-y)*y^2 := by ring
end SignedTransfer
