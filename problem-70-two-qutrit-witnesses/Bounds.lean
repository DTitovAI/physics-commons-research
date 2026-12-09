import Mathlib

namespace TwoQutrits

theorem residual_purity (t : ℝ) :
    let w := (4*t-3)/12
    let tr := 2*(1+t-3*w)+2*(1+t-w)+1+4*(1-w)
    let sq := 2*(1+t-3*w)^2+2*(1+t-w)^2+1+4*(1-w)^2
    tr = 12 ∧ 8*sq-tr^2 = (32*t^2-36)/3 := by
  dsimp
  constructor <;> ring

theorem endpoint (t : ℝ) (h : 8*t^2 = 9) : (32*t^2-36)/3 = 0 := by
  linarith

theorem largest_schmidt_weight (u : ℝ) (hu : 1/2 ≤ u)
    (h : (5:ℝ)/9 ≤ u^2+(1-u)^2) : 2/3 ≤ u := by
  by_contra! hsmall
  have hprod : 0 < (u-1/3)*(2/3-u) :=
    mul_pos (by linarith) (by linarith)
  nlinarith

theorem rank_bounds (a b c d : ℝ) (hbc : 2*d ≤ b+c) (ha : d ≤ a)
    (htail : (1-a)/4 ≤ b+c) (hthree : a+b+c ≤ 1/2) :
    a ≤ 1/3 ∧ a+b+c+d ≤ 2/3 := by
  constructor <;> linarith

#print axioms residual_purity
#print axioms endpoint
#print axioms largest_schmidt_weight
#print axioms rank_bounds

end TwoQutrits
