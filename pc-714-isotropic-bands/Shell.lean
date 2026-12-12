import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination

/- Elementary checks only. No PDE, compactness or probability theorem is imported here. -/
namespace BandChecks

theorem sq_four (k : ℤ) : k^2 % 4 = k % 2 := by
  have hp : k % 2 = 0 ∨ k % 2 = 1 := by omega
  rcases hp with h | h
  · have e : k = 2 * (k / 2) := by omega
    have f : k ^ 2 = 4 * (k / 2) ^ 2 := by
      calc
        _ = (2 * (k / 2)) ^ 2 := congrArg (fun x : ℤ => x ^ 2) e
        _ = _ := by ring
    omega
  · have e : k = 2 * (k / 2) + 1 := by omega
    have f : k ^ 2 = 4 * ((k / 2) ^ 2 + k / 2) + 1 := by
      calc
        _ = (2 * (k / 2) + 1) ^ 2 := congrArg (fun x : ℤ => x ^ 2) e
        _ = _ := by ring
    omega

theorem shell_residue (x y z : ℤ) :
    (x ^ 2 + y ^ 2 + z ^ 2) % 4 = x % 2 + y % 2 + z % 2 := by
  have hx := sq_four x
  have hy := sq_four y
  have hz := sq_four z
  omega

theorem shell_even (x y z : ℤ) :
    (x ^ 2 + y ^ 2 + z ^ 2) % 4 = 0 ↔ x % 2 = 0 ∧ y % 2 = 0 ∧ z % 2 = 0 := by
  rw [shell_residue]
  omega

theorem input_balance (e v d : ℝ) (hv : 0 < v) (hd : 0 ≤ d) :
    e ≤ e - 0 + v * d := by
  have := mul_nonneg (le_of_lt hv) hd
  linarith

theorem signed_matching (u v pos neg m : ℝ) (hm : 0 ≤ m)
    (h : u - v = pos - neg) :
    (u + neg) / (1 + m) = (v + pos) / (1 + m) := by
  have hden : 0 < 1 + m := by linarith
  apply (div_left_inj' (ne_of_gt hden)).2
  linarith

theorem inner_fraction (e : ℝ) :
    1 / (27 * e) * (1/4 : ℝ)^3 = 1 / (1728 * e) := by
  rw [div_mul_eq_mul_div, div_mul_eq_div_div, div_mul_eq_div_div]
  ring

theorem uniform_margin (m d err : ℝ) (hm : 0 ≤ m) (hu : m ≤ 1/4)
    (hd : 0 < d) (he : err ≤ d/8) :
    d/4 < 3*d/4 / (1+m) - err := by
  have hp : 0 < 1 + m := by linarith
  have h : d/2 ≤ 3*d/4 / (1+m) := by
    apply (le_div_iff₀ hp).2
    nlinarith [mul_nonneg (le_of_lt hd) (sub_nonneg.mpr hu)]
  linarith

theorem minimax (a b x c : ℝ) (gap : c ≤ b - a) :
    c / 2 ≤ |x - a| ∨ c / 2 ≤ |x - b| := by
  by_cases h : c / 2 ≤ |x - a|
  · exact Or.inl h
  · right
    linarith [le_abs_self (x-a), neg_le_abs (x-b)]

end BandChecks

#print axioms BandChecks.sq_four
#print axioms BandChecks.shell_residue
#print axioms BandChecks.shell_even
#print axioms BandChecks.input_balance
#print axioms BandChecks.signed_matching
#print axioms BandChecks.inner_fraction
#print axioms BandChecks.uniform_margin
#print axioms BandChecks.minimax
