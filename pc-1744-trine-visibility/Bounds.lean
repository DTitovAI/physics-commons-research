import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/- Auxiliary real estimates for the spin-one visibility and finite test. -/
namespace TrineBounds

theorem score_gap (x y z γ s : ℝ) (hz : x+y+z=0) :
    (x-γ*(2*x^2-s^2))-(y-γ*(2*y^2-s^2))=(x-y)*(1+2*γ*z) := by
  have h : z = -(x+y) := by linarith
  rw [h]
  ring

theorem switch_value (s k γ : ℝ) (h : 2*γ*k=1) :
    (s-k)*(γ*(s+k)-1)=γ*(s-k)^2 := by
  linear_combination (s-k)*h

theorem optimum (h : ℝ) (hh : 4*h^3=1) :
    -(1/6 : ℝ)+(2/3)*h^3=0 := by linarith

theorem second_moments (x y z : ℝ) (h : x+y+z=1/3)
    (hz : z=1/9) (hd : x-y=0) : x=1/9 ∧ y=1/9 := by
  constructor <;> linarith

theorem pure_allowance (w A : ℝ) (ha : A^2 ≤ 10*w) :
    -15*w + 3*(A/(64*(31/10)) + 3*A^2/8) ≤ 1/6000 := by
  have id : (1/6000:ℝ) - (-15*w + 3*(A/(64*(31/10)) + 3*A^2/8)) =
        3/2*(10*w-A^2) + 3/8*(A-5/248)^2 + (1/6000-3/8*(5/248)^2) := by ring
  have he : (0:ℝ) ≤ 1/6000-3/8*(5/248)^2 := by norm_num
  apply sub_nonneg.mp
  rw [id]
  exact add_nonneg (add_nonneg (mul_nonneg (by norm_num) (sub_nonneg.mpr ha))
    (mul_nonneg (by norm_num) (sq_nonneg _))) he

theorem grid (s p : ℝ) (hs : s ≤ 490524/1000000)
    (hp : 0 ≤ p) (hu : p ≤ 22/7) :
    (1-(1/5000:ℝ))*(33/2-32*p^2/(24*72^2)-p^2/(16*15^2)) -
    (16+s+1/6000) > 7/10000 := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hu) (show 0 ≤ 22/7+p by linarith)]

theorem ball (loss gap : ℝ) (hl : loss ≤ 52/100000) (hg : 7/10000 < gap) :
    0 < gap-loss := by linarith
end TrineBounds
