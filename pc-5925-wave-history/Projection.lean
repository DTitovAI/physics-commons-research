import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity

namespace Projection

theorem abel (v b : ℝ) :
    10 - b + 2 * ((v+b)/2) = 10+v := by ring

-- Nonnegative quadratic energy in a projected recurrence.
theorem split (y p x q r : ℝ) (h : y=x+r^2*q) (k : p+q=y) :
    (1-r^2)*y+r^2*p=x := by
  rw [← k] at h ⊢
  linarith

theorem gain (y p x r : ℝ) (h : (1-r^2)*y+r^2*p=x)
    (hp : 0 ≤ p) (hr : r^2 < 1) :
    y ≤ x/(1-r^2) := by
  rw [le_div_iff₀ (by linarith : 0 < 1-r^2)]
  nlinarith [mul_nonneg (sq_nonneg r) hp]

-- Leading order balance between transport phase and flux phase.
theorem leading (n u freq df : ℝ) (hu : u ≠ 0) (hd : df ≠ 0) :
    n*freq+n*(df*u)*(-freq/(u*df))=0 := by
  field_simp
  ring

theorem edge (x y : ℝ) (h : x^2 ≤ 2*x*y) :
    x^2 ≤ 4*y^2 := by
  nlinarith [sq_nonneg (x-2*y)]

-- Infinitesimal conditional reset form.
theorem form (a u d h : ℝ) (hu : u=a) (h0 : h ≠ 0) :
    (a-d)/h^2 = ((u+a-2*d)/h^2)/2 := by
  rw [hu]
  field_simp
  ring

-- Jacobi addition identities with signs isolated.
theorem trapped (k s c d x y w : ℝ) :
    2*k*((c*y + s*x*d*w)/(1-k^2*s^2*x^2))
      = (2*k*c*y + (2*k*s*d)*(x*w))/(1-x^2*(k*s)^2) := by
  have eq : 1-x^2*(k*s)^2=1-k^2*s^2*x^2 := by ring
  rw [eq, ← mul_div_assoc]
  ring

-- Unroll the sample-and-project identity in any additive state space.
theorem memory {X : Type*} [AddCommMonoid X] (q : X →+ X)
    (a m : ℕ → X) (a0 : a 0 = m 0)
    (step : ∀ n, a (n+1) = m (n+1) + q (a n)) (n : ℕ) :
    a n = ∑ j ∈ Finset.range (n+1), q^[j] (m (n-j)) := by
  induction n with
  | zero => simpa using a0
  | succ n ih =>
    rw [step, ih, map_sum]
    conv_rhs => rw [Finset.sum_range_succ']
    simp only [Function.iterate_zero_apply, Nat.sub_zero, Nat.add_sub_add_right,
      Function.iterate_succ_apply']
    rw [add_comm]

end Projection
