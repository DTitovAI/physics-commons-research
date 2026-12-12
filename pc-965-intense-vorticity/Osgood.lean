import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum

/- Selected real-variable steps in Sections 1-4. No PDE or operator claims. -/
open Set Real
namespace Intense

/-- Minimum Hessian eigenvalue of sqrt(W²+|v|²), after squaring. -/
theorem entropyCost (w r : ℝ) (hw : 0 < w) (hr : 0 ≤ r) (hrw : r ≤ 2*w) :
    1/(125*w^2) ≤ (w^2)^2/(w^2 + r^2)^3 := by
  have h : w^2 + r^2 ≤ 5*w^2 := by nlinarith
  have hh := pow_le_pow_left₀ (by positivity) h 3
  apply (div_le_div_iff₀ (by positivity) (by positivity)).mpr
  linarith only [hh]

theorem weakBoundary (g speed relative err B : ℝ) (hg : 0 ≤ g)
    (h : |relative| ≤ speed) (he : |err| ≤ B) :
    -B ≤ g*(speed-relative)-err := by
  linarith [mul_nonneg hg (sub_nonneg.mpr ((le_abs_self relative).trans h)),
            le_abs_self err]

/-- If all later masses exceed J minus an allowance, so does their mean. -/
theorem tubeAverage (ell J B I P : ℝ) (hl : 0 < ell)
    (hm : ell*(J-B) ≤ I) (hu : I ≤ P) :
    J ≤ P/ell+B := by
  have hj : J-B ≤ P/ell := (le_div_iff₀ hl).mpr (by linarith)
  linarith

/-- t = rho^(1/3), d = log(e/rho)^(1/6), c is the tube constant. -/
theorem massPowers (t d c m z w : ℝ) (ht : 0 < t) (hd : 0 < d) (hc : 0 < c) :
    t^6*(m/(c*t/d)+c*t/d*z+w*(c*t/d)^2)+w*t^9 =
       t^5*d*m/c+t^7*c*z/d+w*t^8*c^2/d^2+w*t^9 := by
  field_simp


theorem absorption (M Z C : ℝ) (hz : 0 ≤ Z) (hh : 4*C^2*M^3 ≤ Z)
    (hm : 0 ≤ M) :
    2*C*Real.sqrt (M^3)*Real.sqrt (Z^3) ≤ Z^2 := by
  have he : (2*C*Real.sqrt (M^3)*Real.sqrt (Z^3))^2 ≤ (Z^2)^2 := by
    rw [mul_pow, mul_pow, Real.sq_sqrt (by positivity), Real.sq_sqrt (by positivity)]
    linarith only [mul_le_mul_of_nonneg_right hh (show 0 ≤ Z^3 by positivity)]
  nlinarith [sq_nonneg Z]

/-- Osgood comparison for X=e+Y and the time primitive P of the coefficient. -/
theorem loglogBound (X P dX dP : ℝ → ℝ) (a b : ℝ) (hab : a ≤ b)
    (hx : ∀ t ∈ Icc a b, 1 < X t)
    (cx : ContinuousOn X (Icc a b)) (cp : ContinuousOn P (Icc a b))
    (dx : ∀ t ∈ Ioo a b, HasDerivAt X (dX t) t)
    (dp : ∀ t ∈ Ioo a b, HasDerivAt P (dP t) t)
    (h : ∀ t ∈ Ioo a b, dX t ≤ dP t * X t * log (X t)) :
    log (log (X b)) - P b ≤ log (log (X a)) - P a := by
  have xp : ∀ t ∈ Icc a b, 0 < X t := fun t ht => lt_trans zero_lt_one (hx t ht)
  have lp : ∀ t ∈ Icc a b, 0 < log (X t) := fun t ht => log_pos (hx t ht)
  let F := fun t => log (log (X t)) - P t
  have cf : ContinuousOn F (Icc a b) :=
    ((cx.log (fun t ht => (xp t ht).ne')).log (fun t ht => (lp t ht).ne')).sub cp
  have hm : AntitoneOn F (Icc a b) := by
    apply antitoneOn_of_hasDerivWithinAt_nonpos
      (f' := fun t => dX t / X t / log (X t) - dP t) (convex_Icc a b) cf
    · intro t ht
      rw [interior_Icc] at ht
      have hi := Ioo_subset_Icc_self ht
      exact ((((dx t ht).log (xp t hi).ne').log (lp t hi).ne').sub
          (dp t ht)).hasDerivWithinAt
    · intro t ht
      rw [interior_Icc] at ht
      have hi := Ioo_subset_Icc_self ht
      apply sub_nonpos.mpr
      apply (div_le_iff₀ (lp t hi)).mpr
      apply (div_le_iff₀ (xp t hi)).mpr
      linarith only [h t ht]
  exact hm (left_mem_Icc.mpr hab) (right_mem_Icc.mpr hab) hab

theorem exponent : (0:ℝ) < 1/3 ∧ (1:ℝ)/3 < 1/2 := by norm_num
end Intense
