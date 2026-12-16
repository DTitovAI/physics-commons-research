import Mathlib.Algebra.Group.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith

namespace StripJoin

-- Move an operator past its neighbour without commuting any other pair.
lemma swapFirst {R : Type*} [Monoid R] (a b t : R) (h : a*b=b*a) :
    a*(b*t) = b*(a*t) := by rw [← mul_assoc, h, mul_assoc]

-- The check on the cut does not have to commute with either site operator.
theorem join {R : Type*} [Monoid R] (c l r x y : R)
    (h₁ : l*r=r*l) (h₂ : x*r=r*x) (h₃ : l*y=y*l) :
    c*(l*x*l)*(r*y*r)*c = (c*l*r)*(x*y)*(l*r*c) := by
  simp only [mul_assoc]
  rw [swapFirst l r _ h₁, swapFirst x r _ h₂, swapFirst l y _ h₃]

theorem phaseDiameter (M D δ ε : ℝ)
    (h : ε = M*D^2*δ) (hf : 1-ε ≤ ε) :
    1 ≤ 2*(M*D^2*δ) := by linarith

-- A finished call commutes with every check commuting with each factor.
theorem word_commutes {R : Type*} [Monoid R] (p : R) (w : List R)
    (hw : ∀ a ∈ w, p*a=a*p) :
    p*w.prod=w.prod*p := by
  induction w with
  | nil => simp
  | cons a l ih =>
    rw [List.prod_cons, ← mul_assoc, hw a (by simp), mul_assoc,
        ih (by intro b hb; exact hw b (by simp [hb])), ← mul_assoc]

end StripJoin
