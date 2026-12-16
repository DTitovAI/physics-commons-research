import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace DropletGap
variable {R : Type} [Ring R]

-- x,y denote Q_i,Q_j and p,q their adjoints.
theorem cross (x y p q : R) (h : x*y=y*x) :
    p*x*q*y = (p*q)*(y*x) + p*(x*q-q*x)*y := by
  rw [← h]
  noncomm_ring

-- Q = n - c, with n c = c and c n = c² = 0.
theorem idem (n c : R) (hn : n*n=n) (hl : n*c=c)
    (hr : c*n=0) (h2 : c*c=0) : (n-c)*(n-c)=n-c := by
  rw [sub_mul, mul_sub, mul_sub, hn, hl, hr, h2, sub_zero, sub_zero]

-- Symmetrizing the row bound for the cross error.
theorem paired (u a b : ℝ) (hu : 0 ≤ u) :
    2*u*a*b ≤ u*a^2 + u*b^2 := by
  nlinarith [mul_nonneg hu (sq_nonneg (a-b))]

theorem gap (r e : ℝ) (hr : r ≤ 1/2) (he : 0 < e)
    (h : (1-r)*e ≤ e^2) : 1/2 ≤ e := by
  by_contra! hlt
  nlinarith [mul_pos (sub_pos.mpr hlt) he, mul_le_mul_of_nonneg_right hr he.le]

end DropletGap
#print axioms DropletGap.cross
#print axioms DropletGap.idem
#print axioms DropletGap.paired
#print axioms DropletGap.gap
