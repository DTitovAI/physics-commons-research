import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

namespace Thermal

-- Exact gap to the formerly available power.
theorem gap (x g : ℝ) (a : x < 1) (b : 0 < g) :
    1-x+x*g < 1-x+g := by nlinarith [mul_pos (sub_pos.mpr a) b]

-- Exponent of the thermal term in the propagation criterion.
theorem balance (x g : ℝ) : 1-x+g-g+x-1 = 0 := by ring

-- Controls T*M^x/L for the regional purity cutoff.
theorem slack (x g : ℝ) (a : 1/2 < x) (b : x < 1) (c : g ≤ x/2) :
    (1-x+g) + x*((1-x+g) - (3/2-x)*g) < 1 := by
  have h : 0 < 1+x^2-x/2 := by nlinarith [sq_nonneg x]
  have p : 0 < x/2*(x-1/2)*(2-x) :=
    mul_pos (mul_pos (by linarith) (by linarith)) (by linarith)
  nlinarith [mul_nonneg (sub_nonneg.mpr c) h.le]

-- Endpoint weights on the two sides of the crossover.
theorem short_scale (a : ℝ) (lo : 2 < a) (hi : a < 5/2) :
    0 < 5/2-a ∧ 2-a < 0 ∧ 1-(5/2-a) = a-3/2 ∧
    1/2-(2-a) = a-3/2 := by exact ⟨by linarith, by linarith, by ring, by ring⟩

theorem purity_cost (S E U : ℝ) (h : 0 ≤ S) (e : 1 ≤ E)
    (u : 0 ≤ U) (p : E-1 ≤ U) :
    (S-S/E)*(E*S-S) ≤ U^2*S^2 := by
  have n : 0 ≤ E*S-S := by nlinarith
  have k : S-S/E ≤ U*S := by
    have v : (1-U)*S ≤ S/E := by
      rw [le_div_iff₀ (by linarith : 0 < E)]
      have d : (1-U)*E ≤ 1 := by nlinarith
      nlinarith [mul_le_mul_of_nonneg_right d h]
    linarith
  have l : E*S-S ≤ U*S := by nlinarith
  calc
    _ ≤ (U*S)*(E*S-S) := mul_le_mul_of_nonneg_right k n
    _ ≤ (U*S)*(U*S) := mul_le_mul_of_nonneg_left l (mul_nonneg u h)
    _ = _ := by ring

theorem product_error (x y e : ℝ) (a : |x-1| ≤ 3*e) (b : |y-1| ≤ 3*e)
    (c : 0 ≤ e) (d : e ≤ 1/4) : |x*y-1| ≤ 9*e := by
  obtain ⟨l,h⟩ := abs_le.mp a
  obtain ⟨m,n⟩ := abs_le.mp b
  apply abs_le.mpr
  constructor
  · nlinarith [mul_nonneg (show 0 ≤ x-(1-3*e) by linarith)
        (show 0 ≤ y by linarith), mul_nonneg (show 0 ≤ 1-3*e by linarith)
        (show 0 ≤ y-(1-3*e) by linarith), sq_nonneg e]
  · nlinarith [mul_nonneg (show 0 ≤ (1+3*e)-x by linarith)
        (show 0 ≤ y by linarith), mul_nonneg (show 0 ≤ 1+3*e by linarith)
        (show 0 ≤ (1+3*e)-y by linarith)]

theorem contradiction_bias (e l d : ℝ) (hl : l < 1-2*e)
    (hd : d ≤ l+(1-2*e)) : d < 2*(1-2*e) := by linarith
end Thermal
