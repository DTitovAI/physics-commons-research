import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace EntropySection

theorem cancellation (m a r e u w : ℝ) :
    (m-a) - (u-a+(r+a-e)) - (w-a+(r+a-e)) - (2*r-e+m-u-w+1)
      = 2*a-r-3*(r+a-e)-1 := by ring

theorem shell (a b delta u R d : ℝ)
    (ha : a ≤ R) (hb : b ≤ R)
    (h : (a+b)/2 = delta+u) (hs : R-d < u) : delta < d := by
  linarith

theorem affine_patch (u v a b : ℝ) (hu : u ≤ a) (hv : v ≤ b)
    (h : (u+v)/2 = (a+b)/2) : u = a ∧ v = b := by
  constructor <;> linarith

theorem padding (u t : ℝ) (hu : u ≤ t) :
    0 ≤ t-u ∧ u+(t-u) = t := by
  constructor <;> linarith

theorem positive_contact (a b : ℝ) (h : a < b) :
    a < (a+b)/2 ∧ (a+b)/2 < b := by
  constructor <;> linarith
end EntropySection
