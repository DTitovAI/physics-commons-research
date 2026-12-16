import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/- Algebraic checks for the estimates. Probability, Maxwell theory
   and the asymptotic statements are in the written proofs. -/
namespace Bounds

theorem void (rho R E : ℝ)
    (h : rho*R^3*3 ≤ 5*125*E) :
    3*rho*R^3 ≤ 625*E := by linarith

theorem rearrangement (p c v : ℝ) (hp : 0 ≤ p) (h : p ≤ 2*c*v) :
    p^2 ≤ 4*c^2*v^2 := by
  nlinarith [mul_nonneg (sub_nonneg.mpr h) (show 0 ≤ 2*c*v+p by linarith)]

theorem centroid (a r t : ℝ) (ha : 0 < a) (hr : r ≤ a/100)
    (ht : t ≤ a/100) :
    a/2 + (2*r+2*t) + 2*r < a := by linarith

theorem residual (d w r u v c : ℝ)
    (gap : r < w) (hr : 0 < r) (hu : 0 ≤ u) (hv : 0 ≤ v)
    (low : v - 2*w*c + (w^2-r^2)*u ≤ d) (hd : d < 0) :
    0 < 2*w*c := by
  have q : 0 ≤ w^2-r^2 := by nlinarith
  linarith [mul_nonneg q hu]

theorem ports (p k : ℕ) (hk : 2*p+5 ≤ k) : p/2 ≤ k/3 := by omega

theorem thin (F r h t : ℝ)
    (c : F*(r^2*h+r^3) < t^3) :
    F*((2*r)^2*(h/4)+(2*r)^3/8) < t^3 := by
  linarith
end Bounds
#print axioms Bounds.void
#print axioms Bounds.rearrangement
#print axioms Bounds.centroid
#print axioms Bounds.residual
#print axioms Bounds.ports
#print axioms Bounds.thin
