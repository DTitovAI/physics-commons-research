import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace WiredTrials

-- Finite bad mass estimate after decomposing the average.
theorem average (n g e q t : ℚ) (hne : 0 ≤ e) (hg : g ≤ n)
    (ht : t ≤ g*e + q) : t ≤ n*e + q := by
  linarith [mul_le_mul_of_nonneg_right hg hne]

-- A failed first return leaves a second particle at the departure site.
theorem retry (b h u : ℚ) (hs : b*u = h) :
    b * (u+(1-u)*h-h) = h*(1-h) := by
  calc
    _ = b*u - b*u*h := by ring
    _ = _ := by rw [hs]; ring

theorem returnBound (a f d w : ℚ) (hw : (1-f)*w = a) :
    a + (f+d)*w = w*(1+d) := by rw [← hw]; ring

theorem oneStep (u b r : ℚ) (hu : 0 ≤ u) (hb : 0 ≤ b) (h : b ≤ 1) :
    1-u*b^2 - r ≥ 1-u*b - r := by
  nlinarith [mul_nonneg (mul_nonneg hu hb) (sub_nonneg.mpr h)]

theorem lineRate (l b : ℚ) (hb : (1+l)*b = 1) :
    (1-b)^2*(l+2) = l*(1-b^2) := by
  have a : (1+l)*b * b = b := by rw [hb,one_mul]
  nlinarith only [hb,a]

end WiredTrials
