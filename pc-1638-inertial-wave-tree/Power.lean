import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.LinearCombination

/- Local conservation identities and the stopped-tree error budget. -/
namespace InverseTree

theorem flux (p f b t : ℝ) :
    p*f+p*(1-f)=p ∧
    p*f*b*(1-(1-f)*t) + p*(1-f)*b*(1+f*t)=p*b := by
  constructor <;> ring

theorem variance (f t : ℝ) :
    f * ((1-(1-f)*t)-1)^2 + (1-f)*((1+f*t)-1)^2 =
    f*(1-f)*t^2 := by ring

theorem support (x : ℝ) (hx : 0 ≤ x) (h : x^2 ≤ 1.48) :
    x ≤ 1+(x^2-1)/2-(x^2-1)^2/16 := by
  have h1 : x ≤ 3/2 := by nlinarith
  have h2 : 0 ≤ 8-(x+1)^2 := by nlinarith
  nlinarith [mul_nonneg (sq_nonneg (x-1)) h2]

theorem contraction (f t x y : ℝ) (hf : 0.55 ≤ f) (hf' : f ≤ 0.6)
    (ht : 0.7 ≤ t) (ht' : t ≤ 0.8)
    (hx : 0 ≤ x) (hy : 0 ≤ y)
    (hx' : x^2 = 1-(1-f)*t) (hy' : y^2 = 1+f*t) :
    f*x+(1-f)*y ≤ 0.993 := by
  have h0 : 0 ≤ f := by linarith
  have h1 : 0 ≤ 1-f := by linarith
  have hv : 0.24 ≤ f*(1-f) := by nlinarith
  have ht2 : 0.49 ≤ t^2 := by nlinarith
  have hq := mul_le_mul hv ht2 (by norm_num) (by linarith)
  have ax := support x hx (by nlinarith)
  have ay := support y hy (by nlinarith)
  rw [hx'] at ax
  rw [hy'] at ay
  linarith [mul_le_mul_of_nonneg_left ax h0, mul_le_mul_of_nonneg_left ay h1]

theorem stopped (p q z e b h : ℝ) (mass : p+q+z=1)
    (he : 0 < e) (hh : 1 ≤ b*e) (hq : 0 ≤ q) (hm : q*b ≤ 1)
    (hz : z ≤ h) : 1-e-h ≤ p := by
  have : q ≤ e := by
    nlinarith [mul_le_mul_of_nonneg_left hh hq, mul_le_mul_of_nonneg_left hm he.le]
  linarith
end InverseTree
