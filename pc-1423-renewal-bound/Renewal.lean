import Mathlib.Algebra.Group.Hom.Defs
import Mathlib.Tactic.Abel

/- Algebraic finite-cap identity from section 2. The terminal map includes
   the miss label. This file does not formalize protocols or concentration. -/

namespace Renewal

variable {V W : Type} [AddCommGroup V] [AddCommGroup W]

def block (a : V →+ V) (hit miss : V →+ W) : Nat → V → W
  | 0, x => miss x
  | n + 1, x => hit x + block a hit miss n (a x)

def after (a : V →+ V) : Nat → V → V
  | 0, x => x
  | n + 1, x => after a n (a x)

theorem telescope (a : V →+ V) (hit miss : V →+ W) (n : Nat) (x : V) :
    block a hit miss n (x - a x) =
      hit x - hit (after a n x) +
      (miss (after a n x) - miss (a (after a n x))) := by
  induction n generalizing x with
  | zero => simp [after, block]
  | succ n ih =>
    rw [block, after, map_sub, map_sub, ih (a x)]
    abel

theorem block_add (a : V →+ V) (hit miss : V →+ W) (n : Nat) (x y : V) :
    block a hit miss n (x + y) =
    block a hit miss n x + block a hit miss n y := by
  induction n generalizing x y with
  | zero => simp [block]
  | succ n ih =>
    simp only [block, map_add, ih]
    abel

theorem post_success (a : V →+ V) (hit miss : V →+ W)
    (n : Nat) (x b : V) :
    block a hit miss n b =
      hit x - hit (after a n x) +
      (miss (after a n x) - miss (a (after a n x))) +
      block a hit miss n (a x + b - x) := by
  rw [← telescope, ← block_add]
  congr 1
  abel

end Renewal
