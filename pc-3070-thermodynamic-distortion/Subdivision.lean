import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith

namespace GraphTransport

/-- Each integer square lies above the secant through two consecutive integers. -/
theorem square_support (z h : ℤ) : (2*h+1)*z-h*(h+1) ≤ z^2 := by
  by_cases hz : z ≤ h
  · have p := mul_nonneg_of_nonpos_of_nonpos (show z-h ≤ 0 by omega)
        (show z-h-1 ≤ 0 by omega)
    nlinarith
  · have p := mul_nonneg (show 0 ≤ z-h by omega) (show 0 ≤ z-h-1 by omega)
    nlinarith

/-- Lower bound for the cost of every integer subdivision, with any number of steps. -/
theorem path_square_support (xs : List ℤ) (h : ℤ) :
    (2*h+1)*xs.sum - (xs.length : ℤ)*h*(h+1) ≤ (xs.map (fun z => z^2)).sum := by
  induction xs with
  | nil => simp
  | cons a xs ih =>
    simp only [List.sum_cons, List.length_cons, Nat.cast_add, Nat.cast_one, List.map_cons]
    linarith only [square_support a h, ih]

def travel {X : Type*} (cost : X → X → ℝ) (x : X) : List X → ℝ
  | [] => 0
  | y :: ys => cost x y + travel cost y ys

def endpoint {X : Type*} (x : X) : List X → X
  | [] => x
  | y :: ys => endpoint y ys

/-- Gluing a chain of segments preserves a metric lower bound. -/
theorem segment_bound {X : Type*} (w c : X → X → ℝ)
    (diag : ∀ z, w z z = 0) (tri : ∀ x y z, w x z ≤ w x y + w y z)
    (bound : ∀ x y, w x y ≤ c x y) (x : X) (ys : List X) :
    w x (endpoint x ys) ≤ travel c x ys := by
  induction ys generalizing x with
  | nil => simp [endpoint, travel, diag]
  | cons y ys ih =>
    change w x (endpoint y ys) ≤ c x y + travel c y ys
    exact le_trans (tri x y (endpoint y ys)) (add_le_add (bound x y) (ih y))

/-- The subdivision lower bound at an unbounded clock scale excludes finite action. -/
theorem unbounded_clock (scale : ℕ → ℝ) (grows : ∀ v : ℝ, ∃ n, v < scale n)
    (cost lower : ℝ) (pos : 0 < lower) :
    ¬ (∀ n, scale n * lower ≤ cost) := by
  intro bound
  obtain ⟨n, hn⟩ := grows (cost/lower)
  exact (not_lt_of_ge (bound n)) ((div_lt_iff₀ pos).mp hn)

end GraphTransport

#print axioms GraphTransport.square_support
#print axioms GraphTransport.path_square_support
#print axioms GraphTransport.segment_bound
#print axioms GraphTransport.unbounded_clock
