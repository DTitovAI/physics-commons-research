import Mathlib

namespace RankFourNoise

theorem exchange_rayleigh (a x y z : ℝ) (ha : 2*a^2+a-2 = 0)
    (ha0 : 0 ≤ a) :
    x*y+x*z+y*z-z^2 ≤ a*(x^2+y^2+z^2) := by
  have ident :
      4*(a+1)*(a*(x^2+y^2+z^2) - (x*y+x*z+y*z-z^2)) =
        (2*(a+1)*z-(x+y))^2 + (a+1)*(2*a+1)*(x-y)^2 := by
    linear_combination (x+y)^2 * ha
  have pos : 0 < 4*(a+1) := by positivity
  have nonneg : 0 ≤ 4*(a+1)*(a*(x^2+y^2+z^2)-(x*y+x*z+y*z-z^2)) := by
    rw [ident]
    positivity
  exact sub_nonneg.mp (nonneg_of_mul_nonneg_right nonneg pos)

theorem mixed_one_edge (x y z : ℝ) (h : x^2+y^2+z^2 = 1) :
    2*(z*(x+y))^2 ≤ 1 := by
  have iden : (x^2+y^2+z^2)^2-2*(z*(x+y))^2 =
      (x^2+y^2-z^2)^2+2*(z*(x-y))^2 := by ring
  rw [h] at iden
  nlinarith [sq_nonneg (x^2+y^2-z^2), sq_nonneg (z*(x-y))]

theorem mixed_two_edges (q z : ℝ) (h : (3*z+1)^2+12*q^2 ≤ 4) :
    (3*(q+z)+1)^2 ≤ 7 := by
  nlinarith [sq_nonneg (3*z+1-4*q)]

theorem overlap (a b r : ℝ) (ha : a ≤ 1) (hb : b ≤ 1)
    (h : r ≤ a+b) : r-1 ≤ a ∧ r-1 ≤ b := by
  constructor <;> linarith

theorem unrestricted_margin (r : ℝ) (hr : r ≤ 2) :
    let t : ℝ := 16/15
    let h : ℝ := 33/16
    let u : ℝ := 1/5
    let v : ℝ := 1/96
    151/225 - 2*u*(71/20) - 2*v*(-1+t*(8*(r-1)-4)) +
      u^2*(313/16-4*(h-1)^2*(2-r)) + 2*u*v*(29/4)+7*v^2 ≤ -89/25600 := by
  dsimp
  linarith

#print axioms exchange_rayleigh
#print axioms mixed_one_edge
#print axioms mixed_two_edges
#print axioms overlap
#print axioms unrestricted_margin

end RankFourNoise
