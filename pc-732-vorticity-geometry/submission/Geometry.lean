import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

/- Algebraic steps only. Densities and annulus integrals enter as real numbers. -/
namespace Geometry
theorem blockCost (m M p P h q a i o : ℝ)
    (h1 : 2*h = P-p) (h2 : 2*(q-h) ≤ a*o)
    (h3 : P-M ≤ i+o) (h4 : m-p ≤ a*i) :
    2*q ≤ M-m + (1+a)*(i+o) := by linarith

theorem telescope (p q r a b c d : ℝ)
    (h1 : 2*a ≤ p-q+c) (h2 : 2*b ≤ q-r+d) :
    2*(a+b) ≤ p-r+(c+d) := by linarith

theorem capIdentity (w z : ℝ) (h : z^2 = 1-w^2) :
    w * (1 + z^2 - w^2) = 2*w*z^2 := by
  rw [h]
  ring

theorem density (avg m prop : ℝ)
   (h : avg ≤ m/2 + prop/2) (ha : m ≤ avg) :
   m ≤ prop := by linarith

theorem kernel (x y : ℝ) :
    (x^2-y^2)^2 + (2*x*y)^2 = (x^2+y^2)^2 := by ring

end Geometry
