import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum

/- Auxiliary algebra and calculus. These results do not formalize the PDE,
the moving disc identity, or the estimates for the Biot–Savart operator. -/
open Set
namespace CoherentFlux

/-- The slope numerators form two of the components of the cross product. -/
theorem slope (a b c x y z K : ℝ) (hc : c ≠ 0) (hz : z ≠ 0)
    (hang : (b*z - c*y)^2 + (c*x - a*z)^2 + (a*y - b*x)^2 ≤ K * (c*z)^2) :
    (a/c - x/z)^2 + (b/c - y/z)^2 ≤ K := by
  apply le_of_mul_le_mul_right _ (show (0:ℝ) < (c*z)^2 by positivity)
  have eq : ((a/c - x/z)^2 + (b/c - y/z)^2) * (c*z)^2 =
      (b*z - c*y)^2 + (c*x - a*z)^2 := by field_simp; ring
  rw [eq]
  linarith [sq_nonneg (a*y-b*x)]

theorem boundaryFlux (g relative speed : ℝ) (hg : 0 ≤ g)
    (h : |relative| ≤ speed) : 0 ≤ g * (speed - relative) :=
  mul_nonneg hg (sub_nonneg.mpr ((le_abs_self relative).trans h))

/-- r = t^3, tube length = c*t^2. J is the mass of a starting slice.
A includes both the Cauchy factor and the L2 norm. -/
theorem tubePower (c t J A F : ℝ) (hc : 0 < c) (ht : 0 < t)
    (hs : (c*t^2*J)^2 ≤ (c*t^2)*(A*t^3)^2)
    (hn : 0 ≤ F) (hb : F ≤ 4*t^3*J) :
    c*F^2 ≤ 16*A^2*t^10 := by
  have hh : F^2 ≤ (4*t^3*J)^2 := by nlinarith
  have hh' := mul_le_mul_of_nonneg_left hh hc.le
  have hz := mul_le_mul_of_nonneg_left hs (show 0 ≤ 16*t^2 by positivity)
  apply le_of_mul_le_mul_left _ hc
  linarith only [hz, mul_le_mul_of_nonneg_left hh' hc.le]

theorem enstrophyStep (K M Z dy ν : ℝ) (hv : 0 < ν)
    (h : dy + 2*ν*Z^2 ≤ 2*K*M^2*Z) :
    dy + ν*Z^2 ≤ K^2 * (M^2)^2 / ν := by
  apply (le_div_iff₀ hv).mpr
  nlinarith [mul_le_mul_of_nonneg_left h hv.le, sq_nonneg (K*M^2-ν*Z)]

/-- Integrating factor on a classical regular interval where E' = Y. -/
theorem enstrophyBound (Y E dY : ℝ → ℝ) (k a b : ℝ) (hab : a ≤ b)
    (cY : ContinuousOn Y (Icc a b)) (cE : ContinuousOn E (Icc a b))
    (hy : ∀ t ∈ Ioo a b, HasDerivAt Y (dY t) t)
    (he : ∀ t ∈ Ioo a b, HasDerivAt E (Y t) t)
    (h : ∀ t ∈ Ioo a b, dY t ≤ k * Y t ^ 2) :
    Y b * Real.exp (-k * E b) ≤ Y a * Real.exp (-k * E a) := by
  let f := fun t => Y t * Real.exp (-k * E t)
  let df := fun t => dY t * Real.exp (-k * E t) +
    Y t * (Real.exp (-k * E t) * (-k * Y t))
  have hf : ContinuousOn f (Icc a b) :=
    cY.mul (Real.continuous_exp.comp_continuousOn (continuousOn_const.mul cE))
  have hm : AntitoneOn f (Icc a b) := by
    apply antitoneOn_of_hasDerivWithinAt_nonpos (f' := df) (convex_Icc a b) hf
    · intro t ht
      rw [interior_Icc] at ht
      exact ((hy t ht).mul ((he t ht).const_mul (-k)).exp).hasDerivWithinAt
    · intro t ht
      rw [interior_Icc] at ht
      dsimp [df]
      linarith only [mul_le_mul_of_nonneg_right (h t ht) (Real.exp_pos (-k*E t)).le]
  exact hm (left_mem_Icc.mpr hab) (right_mem_Icc.mpr hab) hab

theorem barrier (b : ℝ) (hb : 0 < b) (hu : b < 1/3) :
    (5+3*b)/2 < 3 ∧ 3*(1+b)/2 < 3 := by constructor <;> linarith

theorem mixed : (0:ℝ) < 1/3 ∧ (1:ℝ)/3 < 1/2 ∧ (2:ℝ)/4 + 3/2 < 5/2 := by
  norm_num
end CoherentFlux
