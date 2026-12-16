import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/- Auxiliary scalar steps only. The hypotheses about measures remain in the paper. -/
namespace Insertion
theorem adjacent (r b n p m x y : ℝ) (hn : 0 < n) (hb : 0 < b)
    (h : r*p=b*m*n) (g : x*p=b*y*n) :
    m*x=r*y := by
  have eq : b*n*(m*x-r*y)=0 := by
    nlinarith [congrArg (fun t : ℝ => t*x) h, congrArg (fun t : ℝ => t*r) g]
  exact sub_eq_zero.mp <| (mul_eq_zero.mp eq).resolve_left (mul_ne_zero hb.ne' hn.ne')

theorem shift_factor (L n center : ℝ) :
    ((n+1-center)^2-(n-center)^2)*L=2*L*(n-center+1/2) := by ring

theorem spectrum (a b c : ℝ) (h : c^2 ≤ a*b) (ha : 0 ≤ a) (hc : 0 < c) :
    0 < a := by
  rcases ha.eq_or_lt with he | he
  · rw [← he, zero_mul] at h
    nlinarith [mul_pos hc hc]
  · exact he

theorem ball (a b : ℝ) (h : a^2 ≤ 1) (g : b^2 ≤ 1) :
    (a-b)^2 ≤ 4 := by nlinarith [sq_nonneg (a+b)]
end Insertion
