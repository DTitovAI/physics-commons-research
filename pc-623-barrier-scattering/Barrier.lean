import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity

namespace Barrier

-- Equality of the endpoint slopes in the clamped odd problem.
theorem slopes (x y D : ℝ) (hx : 0 < x) (hy : x < y)
    (h : -1/2+(D-D^2)/(2*x) = -1/2+(D-D^2)/(2*y)) :
    D = 0 ∨ D = 1 := by
  have hp : 0 < y := by linarith
  have hs : (D-D^2)/(2*x) = (D-D^2)/(2*y) := by linarith
  have hm := (div_eq_div_iff (by positivity : 2*x ≠ 0) (by positivity : 2*y ≠ 0)).mp hs
  have hz : D*(1-D)*(y-x)=0 := by linarith
  rcases mul_eq_zero.mp (mul_eq_zero.mp hz |>.resolve_right (by linarith)) with a | a
  · exact Or.inl a
  · exact Or.inr (by linarith)

-- The gap term for the even modes and the trace bound.
theorem even_gap (j d : ℝ) (hj : 2 ≤ j) (hd : 3*j ≤ d) :
    6*j^2 ≤ d*(d-2) := by
  nlinarith [mul_nonneg (show 0 ≤ d-3*j by linarith) (show 0 ≤ d+3*j-2 by linarith)]

theorem trace_strict (positive c D : ℝ) (hp : 0 < positive)
    (h : c^2 ≤ (11/15)*positive) (hd : -1 ≤ D) :
    0 < positive + D*c^2 := by
  nlinarith [mul_nonneg (show 0 ≤ D+1 by linarith) (sq_nonneg c)]

-- Mass N, first and second kinetic moments P,Q, spectral parameter t.
theorem square_completion (N P Q t b : ℝ) :
    (Q-2*t*P+t^2*N) - 2*b*(t*N-P) =
    Q-2*(t-b)*P+(t-b)^2*N-b^2*N := by ring

theorem radiation_bound (N P Q t b : ℝ) (hb : 0 < b)
    (var : ∀ a : ℝ, b^2*N ≤ Q-2*a*P+a^2*N) :
    t*N-P ≤ (Q-2*t*P+t^2*N)/(2*b) := by
  apply (le_div_iff₀ (by positivity : 0 < 2*b)).mpr
  linarith [var (t-b), square_completion N P Q t b]

theorem annular_sign (s t c b : ℝ) (hs : 0 < s) (ht : t < 0)
    (hc : c ≠ 0) (hb : 0 < b) :
    (c*b*s)*(c*(s+t)) - (c*b*s)^2/b < 0 := by
  have e : (c*b*s)*(c*(s+t)) - (c*b*s)^2/b = c^2*b*s*t := by
    field_simp
    ring
  rw [e]
  exact mul_neg_of_pos_of_neg (by positivity) ht

theorem oscillatory_square {R : Type} [Ring R] (B K F D : R) (h : B*K=K*D) :
    (B*K*F)^2=B*(K*F*K)*D*F := by
  rw [pow_two, show B*K*F*(B*K*F) = B*K*F*(K*D*F) by rw [← h]]
  simp only [mul_assoc]

end Barrier
