import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace Detector

theorem threeSites (p0 p1 p2 p3 r : ℚ)
    (h0 : 0 ≤ p0) (h1 : 0 ≤ p1)
    (h : p0+p1+p2+p3 = 1) (occ : 3*r ≤ p1 + 2*p2 + 3*p3) :
    2*(3*r-2) ≤ 2*p3 := by
  linarith

theorem dense : (2:ℚ) * (3*(4/5) - 2) = 4/5 := by ring

theorem moving (m k R : ℚ) (h : m ≤ 2*k + 6*R + 7) (short : 4*k ≤ m) :
    (2/3)*k - 7/3 ≤ 2*R := by
  linarith

theorem negligible (x y p q c : ℚ)
    (hp : -2*c ≤ x - p) (hq : y - q ≤ 2*c)
    (hs : p = q) : y - x ≤ 4*c := by
  linarith

theorem windowVariance (a m var : ℚ)
    (h : var + (m-a)^2 ≤ a + 6*m) :
    var ≤ 7*a + 9 := by
  linarith only [h, sq_nonneg (m-a-3)]

theorem twoTails (a p : ℚ)
    (ha : 0 < a) (hp : (1-p)*(4*a/9)^2 ≤ p*(8*a)) :
    2*a ≤ p*(2*a+81) := by
  apply le_of_mul_le_mul_left _ ha
  linarith only [hp]

theorem vacuumBound (x y a : ℚ) (hx : x ≤ 2*a) (hy : y ≤ 2*a) :
    |x-y| + x + y ≤ 4*a := by
  rcases le_total x y with h | h
  · rw [abs_of_nonpos (sub_nonpos.mpr h)]
    linarith
  · rw [abs_of_nonneg (sub_nonneg.mpr h)]
    linarith

end Detector
