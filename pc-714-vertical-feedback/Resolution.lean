import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Data.Matrix.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp

/- Supporting inequalities and identities. These do not formalize the PDE. -/
namespace Resolution
open Real

theorem early (m r : ℝ) (hr' : r ≤ 1) :
    (1+m)*r * exp (-(m*r/4)) ≤ 4 := by
  rw [Real.exp_neg, ← div_eq_mul_inv, div_le_iff₀ (Real.exp_pos _)]
  linarith [Real.add_one_le_exp (m*r/4)]

theorem absorb (y z b : ℝ) (hy : 0 ≤ y) (hb : b ≤ 1/2)
    (h : y ≤ 2*z + b*y) : y ≤ 4*z := by
  linarith [mul_le_mul_of_nonneg_right hb hy]

theorem tailSeries (r : ℝ) (hr' : r ≤ 1/2) :
    (3-2*r)/(1-r)^2 ≤ 8 := by
  have hh : 0 < 1-r := by linarith
  apply (div_le_iff₀ (by positivity : 0 < (1-r)^2)).2
  nlinarith [sq_nonneg (1-2*r)]

theorem heatWeight (x p n : ℝ) (hp : 0 < p) (hn : p * exp (-x/4) ≤ n) :
    exp (-x/2) / n^2 ≤ 1 / p^2 := by
  have h : 0 < n := lt_of_lt_of_le (by positivity) hn
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  have hh : (p * exp (-x/4))^2 ≤ n^2 :=
    pow_le_pow_left₀ (by positivity) hn 2
  rw [mul_pow, sq (exp _), ← Real.exp_add, show -x/4 + -x/4 = -x/2 by ring] at hh
  linarith

theorem projectedPair (a z : ℝ) :
    5/4*((a+3/20*a^2*z)^2-(a-3/20*a^2*z)^2) = 3/4*a^3*z := by
  ring

theorem twoLaws (x y z r : ℝ) (h : 2*r ≤ x-y) :
    r ≤ |x-z| ∨ r ≤ |y-z| := by
  by_cases hx : r ≤ |x-z|
  · exact Or.inl hx
  · right
    linarith [le_abs_self (x-z), neg_le_abs (y-z)]

variable {ι : Type} [Fintype ι] [DecidableEq ι]

theorem covariance (P : Matrix ι ι ℝ) (h : P*P=P) :
    (1-P)*(1-P)+P*P = 1 := by
  rw [sub_mul, one_mul, mul_sub, mul_one, h]
  simp

theorem sameProbes (P F : Matrix ι ι ℝ) (h : F*P=0) :
    F*(1-P)=F := by
  rw [mul_sub, mul_one, h, sub_zero]

theorem signedMean (x y z : ℝ) :
    ((z*(x+y))+(-z)*(x-y))/2=z*y := by
  ring

omit [DecidableEq ι] in
theorem rankGain (p w : ι → ℝ) (m d : ℝ) (hm : 0 ≤ m)
    (hp : ∀ i, 0 ≤ p i) (hw : ∀ i, m ≤ w i)
    (hr : 3*d/4 ≤ ∑ i, p i) :
    3*d/4 * m ≤ ∑ i, p i * w i := by
  apply le_trans (mul_le_mul_of_nonneg_right hr hm)
  rw [Finset.sum_mul]
  exact Finset.sum_le_sum (fun i _ => mul_le_mul_of_nonneg_left (hw i) (hp i))

end Resolution
