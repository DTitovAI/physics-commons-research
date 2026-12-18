import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace SheetBound

-- Recover a child from the difference of two compatible children.
-- This identity does not use commutativity of the coefficient algebra.
theorem recover {A : Type*} [Ring A] (M N X Y z H : A)
    (heq : M * X = N * Y) (hdef : X - Y = z * H)
    (hz : M * z = z * M) :
    z * (M * H) = (N - M) * Y := by
  rw [← mul_assoc, ← hz, mul_assoc, ← hdef, mul_sub, heq, sub_mul]

-- The two missing terms in each reduction shift the cutoff by 3.
theorem zero_root (n b p : Int) (h : p ≤ n-2-2*b)
    (lo : b+1 + max 0 (n-2-3*b) ≤ p) : False := by
  linarith only [h,lo,le_max_right (0:Int) (n-2-3*b)]

theorem loss (n : Int) :
    n^2+1+2+2*(n-2)*n = 3*n^2-4*n+3 := by ring

theorem penalty (n d gap : Int)
    (h : 3*n^2+n+6*gap = 4*n^2-2*d) :
    (n-3)*(3*n-10)+6*gap-4 = 2*(2*n^2-10*n+13-d) := by
  linarith only [h]

theorem oddcap (n d : Int) (hn : 2 ≤ n) (hd : d ≤ 1) :
    n^2+2*n-1 ≤ 2*n^2-d := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hn) (show 0 ≤ n by linarith)]

end SheetBound
