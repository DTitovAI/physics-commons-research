import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

/- Elementary steps only. No measure/probability formalization. -/
namespace PairObstruction

-- The rows of J A J^{-1} paired with the rows of A.
theorem dual_frame (a b c d : ℝ) (h : a*d-b*c = 1) :
    (d*a + (-c)*b = 1) ∧ (d*c + (-c)*d = 0) ∧
    ((-b)*a + a*b = 0) ∧ ((-b)*c + a*d = 1) := by
  constructor
  · linarith
  constructor
  · ring
  constructor
  · ring
  · linarith

-- The selected output component controls the input sup distance.
theorem fibre_bound (a R eps s own cross : ℝ)
    (ha : 0 < a) (hr : 0 < R)
    (h1 : a*s ≤ R*own) (h2 : 2*R*cross ≤ a*s)
    (h3 : own ≤ cross+2*eps) :
    s ≤ 4*R*eps/a := by
  apply (le_div_iff₀ ha).mpr
  nlinarith [mul_le_mul_of_nonneg_left h3 hr.le]

-- Logarithms of the union bound, then binary relative entropy.
theorem entropy_step (m k gain logTwo info cost : ℝ)
    (hk : m ≤ 2*k) (hg : 0 ≤ gain)
    (hi : k*gain-m*logTwo ≤ info)
    (hc : info/2-logTwo ≤ cost) :
    m*(gain/4-logTwo/2)-logTwo ≤ cost := by
  nlinarith [mul_le_mul_of_nonneg_right hk hg]

-- Pressure comparison after Jensen, including the sign of the coefficient.
theorem pressure_step (a b p q minusE D : ℝ) (ha : 0 < a) (hab : a < b)
    (he : (b-a)*minusE ≤ q-p) (hD : D = a*minusE-p) :
    D ≤ (a*q-b*p)/(b-a) := by
  apply (le_div_iff₀ (sub_pos.mpr hab)).mpr
  rw [hD]
  nlinarith [mul_le_mul_of_nonneg_left he ha.le]

-- Log version of (6a): variables a,c absorb log(A),log(C1),
-- l=log 2, x=d log R, j=log J_R, budget=H_0 (L_0 R)^d.
theorem spectral_floor (a c l x j budget : ℝ)
    (h : -l/2-(c+x+(3*l+a+x+j/2))/4 ≤ budget) :
    -2*(5*l+a+c)-4*x-8*budget ≤ j := by
  linarith

end PairObstruction
