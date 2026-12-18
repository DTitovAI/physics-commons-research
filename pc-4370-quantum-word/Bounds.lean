import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace WordScore

theorem spectralCauchy (u a b : ℚ) (h : a^2 + b^2 = 1) :
    (u*a + (1-u)*b)^2 ≤ u^2 + (1-u)^2 := by
  calc
    _ ≤ (u*a + (1-u)*b)^2 + (u*b - (1-u)*a)^2 := by
      exact le_add_of_nonneg_right (sq_nonneg _)
    _ = (u^2 + (1-u)^2) * (a^2+b^2) := by ring
    _ = _ := by rw [h,mul_one]

theorem invert (t v : ℚ) (ht : t^2 = 2*v^2-1) :
    ((1-t)/2)^2 + (1-(1-t)/2)^2 = v^2 := by linarith

theorem visibility (r e c s : ℚ) (he : e ≤ r) (hs : s ≤ c) :
    (1-r)*c + r*s ≤ (1-e)*c + e*s := by
  nlinarith [mul_nonneg (sub_nonneg.mpr he) (sub_nonneg.mpr hs)]

theorem rateWitness : (2:ℕ)^9 < 3^6 := by decide

theorem dotProduct (r c s v : ℚ) (h1 : v*c=1-r) (h2 : v*s=r)
    (h3 : v^2=(1-r)^2+r^2) :
    v*((1-r)*c + r*s) = v^2 := by
  calc
    _ = (1-r)*(v*c) + r*(v*s) := by ring
    _ = _ := by rw [h1,h2,h3]; ring

end WordScore
