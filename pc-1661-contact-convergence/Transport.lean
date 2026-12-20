import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination

namespace TriangularTransport

/-- Taylor's affine term in the running-mean comparison. -/
theorem runningMean (m p x y f fp : ℝ) (h : m * y = (m - 1) * p + x) :
    m * (f + fp * (y - p)) = (m - 1) * f + f + fp * (x - p) := by
  linear_combination fp * h

/-- Conditional averaging in one step of the lower comparison. -/
theorem affineMean (b p f fp : ℝ) :
    (1 - b) * (f + fp * (0 - p)) + b * (f + fp * (1 - p))
      = f + fp * (b - p) := by ring

/-- Variance of a mean of r indicators with a common mean and
    nonpositive pair covariance, expressed after multiplication by r. -/
theorem bridgeVariance (r p cov : ℝ) (hr : 1 ≤ r) (hc : cov ≤ 0) :
    p * (1 - p) + (r - 1) * cov ≤ 1 / 4 := by
  have hh := mul_nonpos_of_nonneg_of_nonpos (sub_nonneg.mpr hr) hc
  nlinarith [sq_nonneg (p - 1 / 2)]

def P (a x left : ℝ) : ℝ := x + a * (left - x)

/-- Primitive equation on one cell, in a form without division by h. -/
theorem primitive (a c h z r D L Dn : ℝ) (hz : h * z = D - L)
    (hn : Dn = D - h * c * z + h * r) :
    Dn - P a D L = h * ((a - c) * z + r) := by
  unfold P
  rw [hn]
  linear_combination -a * hz

/-- Multiplication by a variable coefficient across the transport kernel. -/
theorem commutator (a A B D L : ℝ) :
    P a (A * D) (B * L) - A * P a D L = a * (B - A) * L := by
  unfold P
  ring

/-- Full local cancellation, including the consistency terms of both rows. -/
theorem cancellation (a A B An c d h z r s D L Dn : ℝ)
    (hs : d = A * (a - c))
    (hp : Dn - P a D L = h * ((a - c) * z + r)) :
    h * (d * z - s) =
      An * Dn - P a (A * D) (B * L) +
      ((A - An) * Dn + a * (B - A) * L) - h * (A * r + s) := by
  rw [hs]
  unfold P at hp ⊢
  linear_combination -A * hp

/-- The final spatial difference of E=A D. -/
theorem boundary (A B D L : ℝ) :
    B * L - A * D = A * (L - D) + (B - A) * L := by ring

/-- Local summation-by-parts identity, with the two boundary terms retained. -/
theorem abel (D L x y : ℝ) :
    x * (D - L) = x * D - y * L + (y - x) * L := by ring

end TriangularTransport
