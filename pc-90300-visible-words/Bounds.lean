import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith

namespace MajoranaBounds
variable {F : Type*} [Field F] [LinearOrder F] [IsStrictOrderedRing F]

-- Absorb mixed terms in the combinatorial count.
theorem absorb (L h : F) : 2*L*h^2 ≤ L^2+h^4 := by
  nlinarith [sq_nonneg (L-h^2)]

-- The three scalar comparisons in the sign stage.
theorem discarded (x z : F) (hi : x^2-z ≤ 1/512) (drop : z < 1/128) :
    -(1/8) < x ∧ x < 1/8 := by
  have g : x^2 < 1/64 := by linarith
  constructor
  · by_contra b
    have a := le_of_not_gt b
    nlinarith [mul_nonneg_of_nonpos_of_nonpos (show x+1/8 ≤ 0 by linarith)
      (show x-1/8 ≤ 0 by linarith)]
  · by_contra b
    have a := le_of_not_gt b
    nlinarith [mul_nonneg (show 0 ≤ x+1/8 by linarith)
      (show 0 ≤ x-1/8 by linarith)]

theorem retained (x z : F) (lo : z-x^2 ≤ 1/512) (keep : 1/128 ≤ z) :
    3/512 ≤ x^2 := by linarith

theorem clique (w : F) (small : w*(3/512) ≤ 1) : w < 171 := by linarith

theorem drift (r s x y : F) (d : x ≤ (3/8)^2 * r)
    (e : y ≤ (4/5)*x) (p : r ≤ s) : y ≤ (9/80)*s := by linarith

theorem interior : ((8:ℚ)^2+11^2)/15^2 < 1 ∧ (1:ℚ)/8 < (3/8)/2 := by
  constructor <;> norm_num

end MajoranaBounds
