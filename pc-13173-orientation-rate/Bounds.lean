import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace Arctic

/-- A forbidden pair across the two halves of the ordered cube. -/
theorem cross (N i k u w : Nat) (a : i+w ≤ N+1) (b : u+k ≤ N+1) :
    i+k ≤ N+1 ∨ u+w ≤ N+1 := by omega

theorem radius (x y n s : ℝ) (h : s = n+x-y) :
    4*n^2-2*n*(x+y)+x^2-x*y+y^2-3*n^2 =
    x^2-(3*n+s)*x+s^2 := by rw [h]; ring

/-- The quadratic is strictly convex. The tangent line to its sublevel set
is a supporting line for the lower graph. -/
theorem support (s t x y : ℝ) (a : x^2-(3+s)*x+s^2=0)
    (b : y^2-(3+t)*y+t^2=0) :
    (2*s-x)*(t-s) ≤ (3+s-2*x)*(y-x) := by
  nlinarith [sq_nonneg (x-y),sq_nonneg (s-t),sq_nonneg ((x-y)-(s-t))]

/-- At a point strictly above the lower graph, below the second root
when 0 < S ≤ 1 and X ≤ S. -/
theorem other_factor (s x : ℝ) (h : s ≤ 1) (k : x ≤ s) :
    x < (3+s)/2 := by linarith

/-- Interchanging the two adjacent steps switches both exposed sides. -/
theorem swap (x i j : Nat) (h : 2 ≤ x)
    (hStep : (i=x-1 ∧ j=x) ∨ (i=x-2 ∧ j=x-1)) :
    (x-1 ≤ i ↔ x ≤ j) ∧ (i < x-1 ↔ j < x) := by omega

end Arctic
