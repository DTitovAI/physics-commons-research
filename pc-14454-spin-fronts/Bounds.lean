import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace Front

-- Exact rational algebra in the determinant, two-layer example and tilt.
theorem reflectionFactor (x : ℚ) : (1 - 2*x)^2 = 1 - 4*x*(1-x) := by ring

theorem traceStep (u x : ℚ) (hu : 0 ≤ u) (hx : 0 ≤ x) (ux : x ≤ 1) :
    2*(1 - (1-u)*(1-2*x)^2) ≤ 2*u + 8*x := by
  linarith only [sq_nonneg x, mul_nonneg hu (mul_nonneg hx (sub_nonneg.mpr ux))]

theorem twoLayers (a b : ℚ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (ua : a ≤ 2) (ub : b ≤ 2) :
    a ≤ a+b-a*b/2 ∧ b ≤ a+b-a*b/2 ∧ a+b-a*b/2 ≤ a+b := by
  constructor
  · linarith only [mul_nonneg hb (sub_nonneg.mpr ua)]
  constructor
  · linarith only [mul_nonneg ha (sub_nonneg.mpr ub)]
  · linarith only [mul_nonneg ha hb]

theorem exampleBalance : (3:ℚ)*(1/4) - 8*(3/32) = 0 := by ring

theorem exampleSlopes :
    (27:ℚ)/25-3/100-2/25+3/100 = 1 ∧
    -(27:ℚ)/25-3/100+2/25+3/100 = -1 ∧
    -(27:ℚ)/25-4*3/100+9*2/25+16*3/100 = 0 := by
  constructor
  · ring
  constructor <;> ring

theorem oddLegendre (m b q t : ℚ) (h : t = (2*m+1)*b*q) :
    t - b*q = 2*m*b*q := by linarith

theorem timeSaving (u v : ℚ) (hv : u*v = 1) :
    v*(3/2-u) = (3/2)*(v-2/3) := by linarith

end Front
