import Std

/- Prefix boundaries p, existence of a filling, and ability to join
   any two fillings at that boundary. -/
namespace Dimer

variable {P : Type} (existsAt joinedAt : Nat → P → Prop)

theorem shorten {w : Nat} (_hw : 2 ≤ w)
    (cap : ∀ p, existsAt w p → existsAt (w-2) p)
    (splice : ∀ (r : Nat) (p : P), existsAt (w+r) p →
      (∀ q, existsAt w q → existsAt (w-2) q) →
      existsAt (w+r-2) p)
    {n : Nat} (hn : w ≤ n) (p : P) (h : existsAt n p) :
    existsAt (n-2) p := by
  obtain ⟨r, rfl⟩ := Nat.exists_eq_add_of_le hn
  exact splice r p h cap

theorem sameParity {w : Nat} (hw : 2 ≤ w)
    (cap : ∀ p, existsAt w p → existsAt (w-2) p)
    (win : ∀ p, joinedAt w p)
    (peel : ∀ (r : Nat) (p : P),
       (∀ q, joinedAt w q) →
       (∀ q, existsAt w q → existsAt (w-2) q) →
       joinedAt (w+r-2) p → joinedAt (w+r) p) :
    ∀ k p, joinedAt (w+2*k) p := by
  intro k
  induction k with
  | zero => simpa using win
  | succ k ih =>
    intro p
    apply peel (2*(k+1)) p win cap
    rw [show w + 2*(k+1) - 2 = w + 2*k by omega]
    exact ih p

-- Prefixes of arbitrary height with an empty end. No hypothesis
-- at height w+1 is needed for the empty-end induction.
theorem emptyEnd {w : Nat} (hw : 2 ≤ w) (zero : P)
    (cap : ∀ p, existsAt w p → existsAt (w-2) p)
    (win : ∀ p, joinedAt w p)
    (small : ∀ n, n < w → joinedAt n zero)
    (glue : ∀ r, (∀ q, joinedAt w q) →
       (∀ q, existsAt w q → existsAt (w-2) q) →
       joinedAt (w+r-2) zero → joinedAt (w+r) zero) :
    ∀ n, joinedAt n zero := by
  intro n
  induction n using Nat.strongRecOn with
  | ind n ih =>
    by_cases e : n < w
    · exact small n e
    have z : n = w + (n-w) := by omega
    have g := glue (n-w) win cap
    rw [← z] at g
    exact g (ih (n-2) (by omega))

end Dimer
