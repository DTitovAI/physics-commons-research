import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace CanonicalCells

-- Cross term of two conditional densities on a mean-preserving chord.
theorem cross (p x y u v : ℝ) :
    p * x*y + (1-p)*u*v - (p*x+(1-p)*u)*(p*y+(1-p)*v) =
    p*(1-p)*(x-u)*(y-v) := by ring

-- Negative monopole gain absorbs the two linear errors after rescaling.
theorem multipoles (q r x y : ℝ) :
    -q^2+r*q*(x+y)+r^2*x*y ≤ r^2*(x^2+y^2) := by
  nlinarith only [sq_nonneg (2*q-r*(x+y)), sq_nonneg (r*(x-y))]

-- Exact price of restoring the density for a scalar Hilbert coordinate.
theorem restoration (p x y : ℝ) :
    p*x^2+(1-p)*y^2-(p*x+(1-p)*y)^2 = p*(1-p)*(x-y)^2 := by ring

-- A single work site has conditional barycenter b.
theorem endpoints (a b x y : ℝ) (h : a*x+(1-a)*y=b) :
    a*(x-b)^2+(1-a)*(y-b)^2 = a*x^2+(1-a)*y^2-b^2 := by
  rw [← h]
  ring

end CanonicalCells
