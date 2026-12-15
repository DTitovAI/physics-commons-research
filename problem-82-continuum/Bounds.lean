import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Analysis.Real.Pi.Bounds

/- Auxiliary real algebra. The hidden-variable construction is in proof.md. -/
namespace ContinuumCones

theorem largeCharges (q : ℝ) (hq : 1/5 ≤ q) :
    4*q*(1/20)^2 + (1/20)^4 + 6*(1/20)^2 ≤ q^2/2 := by
  nlinarith [sq_nonneg (q-1/5)]

theorem radialClip (A d y normSq : ℝ) :
    A^2 - 2*A*y + normSq =
      (d^2 - 2*d*y + normSq) + 2*(A-d)*(d-y) + (A-d)^2 := by
  ring

theorem clipRemainder (e d y : ℝ) :
    (1+d^2)*e^2 - e^2*(1+y) = e^2*(d^2-y) := by ring

theorem core (p u s l : ℝ) :
    p + (l-p) + s + (u-s-l) = u := by ring

theorem innerAmounts (m u g : ℝ) :
    (u-g)/2+(u-g)/2+(m-u)=m-g ∧ u/2+(m-u)/2=m/2 := by
  constructor <;> ring

theorem splitKernel (x y : ℝ) :
    1+2*x*y+x^2=(1-x)^2+2*x*(1+y) := by ring

theorem firstLayer (t : ℝ) (h : 9/5 ≤ t) :
    192/100+3/2+(2+2*(22/7))*t/20+6*(t/20)^2+15/1000 ≤
      (1+t^2)/(1+(1/20)^2) := by
  apply (le_div_iff₀ (by norm_num : (0:ℝ) < 1+(1/20)^2)).mpr
  nlinarith [sq_nonneg (t-9/5)]

theorem remainingLayers (t : ℝ) (h : 18/5 ≤ t) :
    192/100+3/2+t^2/12+(6+2*(22/7))*t/20+(22/3)*(t/20)^2 ≤
      (1+t^2)/(1+(1/20)^2) := by
  apply (le_div_iff₀ (by norm_num : (0:ℝ) < 1+(1/20)^2)).mpr
  nlinarith [sq_nonneg (t-18/5)]

theorem outerErasures (t : ℝ) (h : 9/5 ≤ t) :
    192/100 ≤ (1+t^2)/(2*(1+(1/20)^2)) := by
  apply (le_div_iff₀ (by norm_num : (0:ℝ) < 2*(1+(1/20)^2))).mpr
  nlinarith [sq_nonneg (t-9/5)]

theorem outerAmounts (b l o m : ℝ) :
    b+(l-b)+o+(m-l-o)=m ∧ (l-b)+b+(m/2-l)=m/2 := by
  constructor <;> ring

theorem largeInnerMass (q : ℝ) (h0 : 0 ≤ q) (hq : q ≤ 1/5) :
    (492/100)*q^2+3*(1/20)^2 < 1/4 := by
  nlinarith [mul_nonneg h0 (sub_nonneg.mpr hq)]

theorem outerMass (q : ℝ) (h0 : 0 ≤ q) (hq : q ≤ 1/36) :
    (4*(246/100)+3)*q^2+(6+4/(9/5)^2+64*(1/20)^2/3)*(1/20)^2+
      4*(22/7)*q*(1/20)^2 < 1/4 := by
  nlinarith [mul_nonneg h0 (sub_nonneg.mpr hq)]

end ContinuumCones
