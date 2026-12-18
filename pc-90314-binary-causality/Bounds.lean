import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace CausalSplit
variable {F : Type*} [Field F] [LinearOrder F] [IsStrictOrderedRing F]

-- E and O are total mismatch weights on equal and unequal input labels.
theorem flip (E O a L : F) (ha : 0 ≤ a) (hO : a ≤ O) (hE : a ≤ E)
    (hs : L^2 ≤ a*(E-a)) : 8*L^2 ≤ (E+O)^2 := by
  have h : 0 ≤ (O-a)*(E+E+O+a) :=
    mul_nonneg (by linarith) (by linarith)
  nlinarith [sq_nonneg (E-3*a)]

theorem budget (E O t L : F) (hn : 0 ≤ E+O)
    (ht : 2*t^2 ≤ 1) (h : 8*L^2 ≤ (E+O)^2) :
    4*t*L ≤ E+O := by
  have m : 2*t^2*(8*L^2) ≤ 1*(8*L^2) :=
    mul_le_mul_of_nonneg_right ht (mul_nonneg (by norm_num) (sq_nonneg L))
  have k : (4*t*L)^2 ≤ (E+O)^2 := by linarith
  by_contra h0
  have h' := lt_of_not_ge h0
  have w : 0 < (4*t*L-(E+O))*(4*t*L+(E+O)) :=
    mul_pos (by linarith) (by linarith)
  linarith

theorem rectangle (E O t L b p x y : F) (h : 4*t*L ≤ E+O)
    (eq : E+O = 4*(x+y-2*b)) (d : 4*(p-b) ≤ 2*t*L) :
    p ≤ (x+y)/2 := by linarith

theorem cut (s p x y : F) (h : s ≤ p) (r : p ≤ (x+y)/2) :
    1 ≤ 1-s+x/2+y/2 := by linarith

theorem interior : 2*(3/5:ℚ)^2 < 1 ∧ 2-4*(3/5:ℚ) < 0 := by
  constructor <;> norm_num

end CausalSplit
