import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Analysis.Real.Pi.Bounds

/- Local algebra and tail comparison. No assumptions about the compiler's
   knowledge of spin measures or of integrals on rotation groups. -/
namespace Rotor

noncomputable def P (n a : ℝ) := (n*a-1)/(n-1)
noncomputable def alt (n a b : ℝ) :=
  P n b * ((1+2*a)/(n*(n+2))) + (1-b)*a/(n*(n-1))

theorem alternating (n a b : ℝ) (hn : 3 ≤ n) :
    alt n a b - alt n (1/n) b - alt n a (1/n) + alt n (1/n) (1/n)
    = (n-2)/(n*(n-1)*(n+2))*(a-1/n)*(b-1/n) := by
  have u : 0 < n := by linarith
  have v : 0 < n-1 := by linarith
  have w : 0 < n+2 := by linarith
  unfold alt P
  field_simp
  ring

theorem doubled (n a b : ℝ) (hn : 3 ≤ n) :
    P n b * ((1+2*a)/(n*(n+2))) + (1-b)/(n*(n-1)) - 1/n^2
      = 2/((n-1)*(n+2))*(a-1/n)*(b-1/n) := by
  have u : 0 < n := by linarith
  have v : 0 < n-1 := by linarith
  have w : 0 < n+2 := by linarith
  unfold P
  field_simp
  ring

theorem adjacent (n a b : ℝ) :
    a*b/n - (1/n)*b/n - a*(1/n)/n + (1/n)*(1/n)/n =
      (a-1/n)*(b-1/n)/n := by ring

theorem sharedGain (u v w c : ℝ) (hc : 0 < c)
    (h₁ : (1+c)*u ≤ v) (h₂ : w ≤ v) :
    c/(1+c)*w ≤ v-u := by
  have z : 0 < 1+c := by linarith
  rw [div_mul_eq_mul_div, div_le_iff₀ z]
  nlinarith

theorem strictTail (A E c w x : ℝ) (ha : c*w ≤ A)
    (he : |E| ≤ x*w) (hx : x < c) (hw : 0 < w) : 0 < A+E := by
  have t := (abs_le.mp he).1
  nlinarith

#print axioms alternating
#print axioms doubled
#print axioms strictTail
end Rotor
namespace Rotor

theorem crossTransfer_pos (n : ℝ) (hn : 3 ≤ n) :
    0 < (2 / (n*(n+2)))^2 * (1/2-1/n) := by
  have u : 0 < n := by linarith
  have w : 1/n < 1/2 := by
    rw [div_lt_iff₀ u]
    linarith
  exact mul_pos (by positivity) (sub_pos.mpr w)

theorem transferSameEdge (n : ℝ) (hn : 3 ≤ n) :
    3/(n*(n+2)) - 1/n^2 = 2*(n-1)/(n^2*(n+2)) := by
  have u : 0 < n := by linarith
  have v : 0 < n+2 := by linarith
  field_simp
  ring

theorem doubleTriangleMean (n : ℝ) (hn : 3 ≤ n) :
    (n-2)*(3/(n*(n+2))) + (1+2/n)*(1/n) - 2/n =
      2*(n-2)*(n-1)/(n^2*(n+2)) := by
  have u : 0 < n := by linarith
  have v : 0 < n+2 := by linarith
  field_simp
  ring

theorem twoCuts (n : ℝ) (hn : 3 ≤ n) : (n+2)^2 < 8*n*(n-1) := by
  have x : 0 ≤ n-3 := by linarith
  nlinarith [sq_nonneg (n-3)]

theorem doubledBase (n : ℝ) (hn : 3 ≤ n) :
    (n+2)^3 < 8*(n-1)*n^2 := by
  have t : 0 ≤ n-3 := by linarith
  have e : 8*(n-1)*n^2 - (n+2)^3 =
      7*(n-3)^3+49*(n-3)^2+93*(n-3)+19 := by ring
  have x : 0 < 7*(n-3)^3+49*(n-3)^2+93*(n-3)+19 := by positivity
  linarith

#print axioms crossTransfer_pos
#print axioms transferSameEdge
#print axioms doubleTriangleMean
#print axioms twoCuts
#print axioms doubledBase
end Rotor
