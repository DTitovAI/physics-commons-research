import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace ConeWalk
variable {R : Type} [Ring R]

-- The variable b already includes the scalar factor M^(-2).
def q (a b : R) : ℕ → R
  | 0 => 0
  | n+1 => b + (1-b*a) * q a b n

theorem rightResidual (a b : R) (n : ℕ) :
    q a b n * a = 1-(1-b*a)^n := by
  induction n with
  | zero => simp [q]
  | succ n ih =>
    rw [q, add_mul, mul_assoc, ih, pow_succ']
    noncomm_ring

theorem compareInverse (a b c : R) (n : ℕ) (h : a*c=1) :
    c - q a b n = (1-b*a)^n * c := by
  have hq := congrArg (fun x : R => x * c) (rightResidual a b n)
  rw [mul_assoc, h, mul_one, sub_mul, one_mul] at hq
  rw [hq]
  noncomm_ring

theorem signedFloor (r l : ℝ) (hr : 0 ≤ r) (hl : 0 ≤ l) :
    |r-l| ≤ r+l := by
  rw [abs_le]
  constructor <;> linarith

theorem twoGaps (e : ℝ) (he : e < 1/8) :
    0 < (3:ℝ)/4-1/8-1/2-e ∧ 0 < (4:ℝ)-2-3/4-1/8-e := by
  constructor <;> linarith

#print axioms rightResidual
#print axioms compareInverse
#print axioms signedFloor
#print axioms twoGaps
end ConeWalk
