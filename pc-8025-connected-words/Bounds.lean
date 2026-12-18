import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace ConnectedWord

variable {F : Type*} [Field F] [LinearOrder F] [IsStrictOrderedRing F]

theorem cross_bound (x y : F) : 2*x*y ≤ x^2+y^2 := by
  nlinarith [sq_nonneg (x-y)]

theorem merge (a b g : F) (hg : 0 ≤ g) (h : a ≤ 1-b) :
    (1-g)+g*a ≤ 1-g*b := by
  nlinarith [mul_le_mul_of_nonneg_left h hg]

theorem prefix_bound (eps g x y z : F) (hg : 0 < g) (hs : g ≤ 1)
    (ht : 1-eps ≤ z+y) (hy : y ≤ (1-g)*x) (hx : g*x ≤ eps) :
    1-eps/g ≤ z := by
  have hp : x ≤ eps/g := (le_div_iff₀ hg).2 (by linarith)
  have hq := mul_le_mul_of_nonneg_left hp (sub_nonneg.mpr hs)
  have id : g*(eps/g) = eps := mul_div_cancel₀ eps hg.ne'
  linarith

theorem patch_estimate (n a b : F) (hn : 0 ≤ n) (ha : 4*n*a^2 ≤ 1/2) :
    2*n*(a+b)^2 ≤ 1/2 + 4*n*b^2 := by
  nlinarith [mul_nonneg hn (sq_nonneg (a-b))]

theorem final_bound (e u v : F) (hp : 0 < u+v)
    (h : 1-e*u ≤ 1/2+e*v) : 1/(2*(u+v)) ≤ e := by
  apply (div_le_iff₀ (by linarith : 0 < 2*(u+v))).2
  linarith

theorem second_constants :
    (2/5 : ℚ)*(1+1/4) = 1/2 ∧ 1 - (4/5 : ℚ)^2 = 9/25 ∧
    (32 : ℚ)/(9/25) = 800/9 := by norm_num

end ConnectedWord
