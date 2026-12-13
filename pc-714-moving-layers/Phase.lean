import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/- Scalar components of the moving-phase argument. No PDE formalization is claimed. -/
namespace MovingPhase
open Real

theorem detuned_projection (a : ℝ) :
    a/2 - ((a/2+a/2)/3) = a/6 ∧ 0 - (a/2+a/2)/3 * (-1) = a/3 := by
  constructor <;> ring

theorem shifted_rate (l N : ℝ) :
    (N*l)^2+1+((N*l+1)^2+1)-3 = 2*(N*l)^2+2*N*l := by
  ring

theorem high_block_sum (a b : ℝ) :
    2*a*b ≤ a^2 + b^2 := by
  nlinarith [sq_nonneg (a-b)]

theorem absorbed_frequency (x : ℝ) :
    (1+x) * exp (-(x^2/2)) ≤ 2 := by
  rw [Real.exp_neg, ← div_eq_mul_inv, div_le_iff₀ (Real.exp_pos _)]
  nlinarith [Real.add_one_le_exp (x^2/2),sq_nonneg (x-1/2)]

theorem denominator (x y : ℝ) (hx : 0 < x) (hy : 0 < y)
    (a : ℝ) (hb : a ≤ 1/x) (hc : a ≤ 1/y) :
    a ≤ 2/(x+y) := by
  apply (le_div_iff₀ (by positivity : 0 < x+y)).2
  linarith [(le_div_iff₀ hx).1 hb,(le_div_iff₀ hy).1 hc]

theorem early_heat (s d : ℝ) (hs : 0 ≤ s) (hd : 0 < d) (h : s ≤ 1/d) :
    d^2/2 ≤ d/(s+1/d) := by
  have h1 := (le_div_iff₀ hd).1 h
  field_simp
  nlinarith [mul_le_mul_of_nonneg_left h1 hd.le]

theorem early_contradiction (x y : ℝ)
    (hx : 0 < x) (hy : y ≤ x/24) (hp : x ≤ 16 * Real.sqrt 2 * y) :
    False := by
  have h : Real.sqrt 2 < 3/2 := by
    nlinarith [Real.sq_sqrt (show (0:ℝ) ≤ 2 by norm_num)]
  have hq : 0 < y := by
    by_contra! hneg
    nlinarith [mul_nonpos_of_nonneg_of_nonpos (Real.sqrt_nonneg 2) hneg]
  nlinarith [mul_lt_mul_of_pos_right h hq]

theorem contraction (a b s f : ℝ)
    (hs : 0 < s) (h1 : a ≤ f + a/4 + s*b) (h2 : b ≤ a/(4*s)) :
    a ≤ 2*f := by
  have h3 := (le_div_iff₀ (by positivity : 0 < 4*s)).1 h2
  linarith

theorem carrier_variance (p a b : ℝ) :
    p*a^2+(1-p)*b^2-(p*a+(1-p)*b)^2=p*(1-p)*(a-b)^2 := by
  ring

theorem oracle_gap (s q : ℝ) (hs : 3/4 ≤ s) (hq : s^2 ≤ q) :
    9/16 ≤ q := by
  nlinarith

theorem spectral_tail (x p n : ℝ) (hp : 0 < p)
    (h : p * exp (-x/4) ≤ n) :
    exp (-x/2)/n^2 ≤ 1/p^2 := by
  have hn : 0 < n := lt_of_lt_of_le (by positivity) h
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  have hz := pow_le_pow_left₀ (by positivity) h 2
  rw [mul_pow, sq (exp _), ← Real.exp_add, show -x/4 + -x/4 = -x/2 by ring] at hz
  linarith

theorem risk_separation (x y z r : ℝ) (h : 2*r ≤ x-y) :
    r ≤ |x-z| ∨ r ≤ |y-z| := by
  by_cases hx : r ≤ |x-z|
  · exact Or.inl hx
  · right
    linarith [le_abs_self (x-z), neg_le_abs (y-z)]

theorem ball_split (n : ℝ) (hn : 2 ≤ n) :
    (1^2+1^2+(n-1)^2 < n^2) ∧ (n^2 < 1^2+1^2+(n+1)^2) := by
  constructor <;> nlinarith

theorem carrier_balance (u z k : ℝ) :
    (u^2/4 - (u*z/2)^2/4) + (u*z/2)^2/4 = u^2/4 ∧
    k*(u^2/4 - (u*z/2)^2/4) - k*(u^2/4) = -k*u^2*z^2/16 := by
  constructor <;> ring

theorem weighted_shell (n : ℝ) (hn : 2 ≤ n) :
    ((1 + 1 + (n-1)^2)/n^2-1)/16 = (3-2*n)/(16*n^2) := by
  have hn0 : n ≠ 0 := by linarith
  field_simp
  ring

theorem two_shear_laws (x : ℝ) :
    3/4 + (2*x^2 - 1)/4 - x = (1-x)^2/2 := by
  ring

theorem small_shift_remainder (a h : ℝ) (hh : 0 ≤ h)
    (hu : a + h ≤ 1/2) :
    h^4 / ((1-a)^4*(1-a-h)) ≤ h^4 / (1-a-h)^5 := by
  have hz : 0 < 1-a-h := by linarith
  have hy : 0 < 1-a := by linarith
  apply div_le_div_of_nonneg_left (by positivity) (by positivity)
  rw [pow_succ (1-a-h) 4]
  apply mul_le_mul_of_nonneg_right _ hz.le
  exact pow_le_pow_left₀ hz.le (by linarith) 4

end MovingPhase
