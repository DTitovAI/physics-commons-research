import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

/- Scalar proof steps only. Matrices, functional calculus, and limits are on paper. -/
namespace Marginal

-- Consequences of the product comparator and repaired extension.
theorem sandwich (p a b phi e w : ℝ)
    (hp : a ≤ p+e) (hb : b ≤ a) (hl : phi ≤ b)
    (hr : p ≤ phi+w) :
    p-w ≤ b ∧ b ≤ p+e ∧ a-b ≤ e+w := by
  constructor
  · linarith
  constructor <;> linarith

-- The entropy defect at the midpoint is bounded using Pinsker.
theorem midpoint (p q m d r : ℝ) (hm : p ≤ m)
    (hgap : d^2/8 ≤ (p+q)/2-m) (hq : q-p ≤ r) :
    d^2 ≤ 4*r := by
  linarith

-- tanh(u) >= u/(1+u) after setting E=exp(2u).
theorem log_mean_factor (u E : ℝ) (hu : 0 ≤ u)
    (he : 1+2*u ≤ E) : u/(1+u) ≤ (E-1)/(E+1) := by
  apply (div_le_div_iff₀ (by linarith : 0 < 1+u) (by linarith : 0 < E+1)).mpr
  nlinarith

-- Comparing Jensen's lower bound v/(1+u) with its uniform estimate.
theorem response (u m v b : ℝ) (hu : 0 ≤ u) (hm : 0 ≤ m)
    (hv : m ≤ v) (hb : u ≤ b) :
    m/(1+b) ≤ v/(1+u) := by
  apply (div_le_div_iff₀ (by linarith : 0 < 1+b) (by linarith : 0 < 1+u)).mpr
  nlinarith [mul_le_mul_of_nonneg_left hb hm,
    mul_le_mul_of_nonneg_right hv (by linarith : 0 ≤ b)]

-- Same constrained physical energy, strict entropy loss away from equilibrium.
theorem unique_max (beta U V S T d : ℝ) (hd : d > 0)
    (h : d^2/2 ≤ (beta*U-S)-(beta*V-T)) (hU : U = V) : S < T := by
  rw [hU] at h
  nlinarith [sq_pos_of_pos hd]

end Marginal
