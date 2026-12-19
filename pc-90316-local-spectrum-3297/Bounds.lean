import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace CornerDefect

-- One eigenvalue pays at most its deficit from one.
theorem deficit (x : Rat) : x-x*x ≤ 1-x := by
  nlinarith [sq_nonneg (1-x)]

-- A whole finite list pays at most the excess rank.
theorem budget (xs : List Rat) :
    (xs.map (fun x => x-x*x)).sum ≤ (xs.length : Rat) - xs.sum := by
  induction xs with
  | nil => simp
  | cons x xs ih =>
    simp only [List.map_cons, List.sum_cons, List.length_cons, Nat.cast_add, Nat.cast_one]
    linarith [deficit x]

-- Defect on the interval [a,1-a].
theorem middle (x a : Rat) (lo : a ≤ x) (hi : x ≤ 1-a) :
    a*(1-a) ≤ x*(1-x) := by
  nlinarith [mul_nonneg (sub_nonneg.mpr lo) (sub_nonneg.mpr hi)]

-- Expansion of (1+p(u-1))(1+p(v-1)) with uv=1, in a commutative algebra.
theorem parametrix (p u v : Rat) (h : u*v=1) :
    (1+p*(u-1))*(1+p*(v-1)) - 1 = (p*p-p)*(u-1)*(v-1) := by
  have h1 : p*(u*v)=p*1 := congrArg (fun x : Rat => p*x) h
  linarith only [h1]

-- A two-family overlap costs only one copy in the orthogonal limit.
theorem bessel (a b e : Rat) (he : 0 ≤ e) :
    a^2 + b^2 + 2*e*a*b ≤ (1+e)*(a^2+b^2) := by
  nlinarith [mul_nonneg he (sq_nonneg (a-b))]

end CornerDefect
