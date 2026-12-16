import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/- Auxiliary algebra for the squared-distance and width estimates. -/
namespace Width

theorem spectral_factor (x a b : ℝ) :
    (x - a*b)^2 - (b-a)^2*x = (x-a^2)*(x-b^2) := by ring

theorem gap_bound (x a b : ℝ) (h : x ≤ a^2 ∨ b^2 ≤ x)
    (hab : a^2 ≤ b^2) : (b-a)^2*x ≤ (x-a*b)^2 := by
  apply sub_nonneg.mp
  rw [spectral_factor]
  rcases h with hl | hr
  · exact mul_nonneg_of_nonpos_of_nonpos (sub_nonpos.mpr hl)
        (sub_nonpos.mpr (le_trans hl hab))
  · exact mul_nonneg (sub_nonneg.mpr (le_trans hab hr)) (sub_nonneg.mpr hr)

theorem paired_kernel (x y : ℝ) (hx : 0 < x) (hm : 0 < x-y) (hp : 0 < x+y) :
    2/x ≤ 1/(x-y) + 1/(x+y) := by
  field_simp
  nlinarith [sq_nonneg y]

theorem certificate (d r loss : ℝ) (loc : r^2 ≤ d^2 + loss)
    (good : loss < r^2) (hd : 0 ≤ d) : 0 < d := by
  by_contra h
  have hz : d = 0 := le_antisymm (le_of_not_gt h) hd
  rw [hz] at loc
  linarith

theorem relative (a b : ℝ) : (a+b)^2 = 4*(a*b)+(b-a)^2 := by ring

end Width
#print axioms Width.spectral_factor
#print axioms Width.gap_bound
#print axioms Width.paired_kernel
#print axioms Width.certificate
#print axioms Width.relative
