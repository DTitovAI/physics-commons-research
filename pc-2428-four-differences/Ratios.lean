import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity

namespace Ratios

theorem fibonacci_norm (p n : ℤ) :
    (p+n)^2-(p+n)*p-p^2 = -(p^2-p*n-n^2) := by ring

theorem golden_bound (m n t : ℝ) (ht : t^2 = t+1)
    (ht1 : 1 ≤ t) (ht2 : t ≤ 2) (hn : 1 ≤ n)
    (hnear : |m-n*t| ≤ 1/2) (hnorm : 1 ≤ |m^2-m*n-n^2|) :
    1/(4*n) ≤ |m-n*t| := by
  have hp : 0 < n := by linarith
  have h : (m-n*t)*(m-n*(1-t)) = m^2-m*n-n^2 := by
    linear_combination -n^2 * ht
  have h' : |m-n*(1-t)| ≤ 4*n := by
    rcases abs_le.mp hnear with ⟨h1,h2⟩
    apply abs_le.mpr
    constructor <;> nlinarith
  rw [← h, abs_mul] at hnorm
  exact (div_le_iff₀ (by positivity : 0 < 4*n)).mpr
    (hnorm.trans (mul_le_mul_of_nonneg_left h' (abs_nonneg _)))

-- Separated distances in a dyadic block give a summable comparison.
theorem compare (u j c N : ℝ) (hj : 0 < j) (hc : 0 < c) (hN : 0 < N)
    (h : c*j/N ≤ u) : 1/u^2 ≤ (N/c)^2*(1/j^2) := by
  have hu : 0 < u := lt_of_lt_of_le (by positivity) h
  have hs := (div_le_iff₀ hN).mp h
  have hs' := pow_le_pow_left₀ (show 0 ≤ c*j by positivity) hs 2
  field_simp
  nlinarith

theorem telescoper (j : ℝ) (hj : 1 ≤ j) :
    1/j^2 ≤ 2*(1/j - 1/(j+1)) := by
  have hp : 0 < j := by linarith
  field_simp
  nlinarith

theorem rotations (x y z r w : ℝ)
    (h1 : |x-y| ≤ r) (h2 : |y-z| ≤ r) (h3 : |z-w| ≤ r) :
    |x-w| ≤ 3*r := by
  rcases abs_le.mp h1 with ⟨a,b⟩
  rcases abs_le.mp h2 with ⟨c,d⟩
  rcases abs_le.mp h3 with ⟨e,f⟩
  apply abs_le.mpr
  constructor <;> linarith

theorem rotations_four (x y z w v r : ℝ)
    (h1 : |x-y| ≤ r) (h2 : |y-z| ≤ r) (h3 : |z-w| ≤ r)
    (h4 : |w-v| ≤ r) : |x-v| ≤ 4*r := by
  rcases abs_le.mp (rotations x y z r w h1 h2 h3) with ⟨a,b⟩
  rcases abs_le.mp h4 with ⟨c,d⟩
  apply abs_le.mpr
  constructor <;> linarith

end Ratios
