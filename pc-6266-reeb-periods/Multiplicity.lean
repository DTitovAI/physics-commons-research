import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/- Arithmetic consequences of exactness, the local iteration estimate,
   the averaging step and the finite Bessel bound. No Floer theory in Lean. -/
namespace RankOne
theorem crossing (r q : ℕ) (h : 2*r+2*q=1+1) :
    r ≤ 1 ∧ (0 < r → q = 0) := by omega

theorem grades (d k e : ℤ) (h : k=d+1 ∨ k+1=d+1)
    (tot : k+(k+1)=(d+1)+e) :
    (k=d+1 ∧ e=d+2) ∨ (k=d ∧ e=d) := by omega

theorem convex (n k μ : ℤ) (hk : 1 ≤ k) (hμ : n+1 ≤ μ) :
    n-1+2*k ≤ k*μ-(k-1)*(n-1) := by
  nlinarith

theorem window (m u v a b : ℕ) (mid : 2*m ≤ u+v)
    (left : u ≤ 2*a) (right : v ≤ 2*b) : m ≤ a+b := by omega

theorem excludeHits (h k a b : ℤ) (split : a = k*b+h)
    (h₁ : 0 ≤ h) (h₂ : h < b) :
    2*k*b ≤ 2*a ∧ 2*a < (2*k+2)*b := by
  constructor <;> linarith

theorem total (C s rho m : ℝ) (hc : 0 < C)
    (hs : s ≤ 2*rho) (hm : m ≤ 2*C*s) : m ≤ 4*C*rho := by
  nlinarith

theorem bessel (b x a r : ℝ) (hr : 0 ≤ r)
    (h : r = b^2 - x*a^2) : x*a^2 ≤ b^2 := by linarith
end RankOne
#print axioms RankOne.crossing
#print axioms RankOne.grades
#print axioms RankOne.convex
#print axioms RankOne.window
#print axioms RankOne.excludeHits
#print axioms RankOne.total
#print axioms RankOne.bessel
