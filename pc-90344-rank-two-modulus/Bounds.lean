import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace TwoScale

-- Subtraction of V^2 S = conjugate(P) Q, in scalar coordinates.
theorem subtract_product (r t a b p q x y : Rat)
    (h : r*a = p*q) (k : t*b = x*y) :
    (r-t)*a = (p-x)*q + x*(q-y) - t*(a-b) := by
  linarith

-- The cross term has to be bounded by the product of the smaller scales.
theorem use_min (z m w : Rat) (z0 : 0 ≤ z) (hz : z ≤ m) (hw : z ≤ w) :
    z*z ≤ m*w := by
  exact mul_le_mul hz hw z0 (le_trans z0 hz)

-- Cleared-denominator form of theta^2 min(M,w)^2 <= K d e/v.
theorem rate (d m w v z e K : Rat)
    (hd : 0 ≤ d) (h : d*(m*w) ≤ K*(v*v*v)*e) (hmin : z*z ≤ m*w) :
    d*d*(z*z) ≤ K*(v*v*v)*d*e := by
  have t := mul_le_mul_of_nonneg_left h hd
  have u := mul_le_mul_of_nonneg_left hmin (mul_nonneg hd hd)
  linarith

-- A relative radius change of the off-diagonal is controlled by the phase term.
theorem relative (c t b q : Rat) (ht : 1 ≤ t) (h : b ≤ q) :
    c+(t-1)*b ≤ c+(t-1)*q := by
  exact add_le_add_right (mul_le_mul_of_nonneg_left h (sub_nonneg.mpr ht)) c

end TwoScale
