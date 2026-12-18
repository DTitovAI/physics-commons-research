import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace NestedBell

-- The two joint zeros and the two double hits of the outer construction.
def outer (x y b d c e : Bool) : Bool :=
  (!x && !b && !c) || (x && d && !e) || (!y && b && e) || (y && !d && c)

theorem both_on (x y b d c e : Bool) :
    (outer x y b d c e && outer (!x) (!y) b d c e) =
      ((!b && d && !c && !e) || (b && !d && c && e)) := by
  cases x <;> cases y <;> cases b <;> cases d <;> cases c <;> cases e <;> rfl

theorem both_off (x y b d c e : Bool) :
    (!(outer x y b d c e || outer (!x) (!y) b d c e)) =
      ((b && !d && !c && !e) || (!b && d && c && e)) := by
  cases x <;> cases y <;> cases b <;> cases d <;> cases c <;> cases e <;> rfl

variable {F : Type*} [Field F] [LinearOrder F] [IsStrictOrderedRing F]

theorem negative_excludes (l z t : F) (hz : z = 0 ∨ z = 1)
    (h0 : 1 = l * (1-z)) (ht : 0 ≤ t)
    (hminus : 1 - (-1/3 : F) = l * (1-t)) : False := by
  rcases hz with hz | hz
  · rw [hz, sub_zero, mul_one] at h0
    rw [← h0, one_mul] at hminus
    linarith
  · rw [hz, sub_self, mul_zero] at h0
    linarith

theorem separation :
    (1 - 1 / (2*512*1024) : ℚ) * (1 - 1/512) + 1 / (2*512*1024) * 1024 < 1 := by
  norm_num

end NestedBell
