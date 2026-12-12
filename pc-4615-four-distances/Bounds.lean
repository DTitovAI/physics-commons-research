import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.GCongr

/- Local scalar implications only. The spherical identities, PDE hypotheses
   and interval computations are in the paper and the Python certificate. -/
namespace FrozenShells

theorem shell_constant (r : ℝ) (h : r^2 = 702) :
    5/4 + 64*r/28 < 62 := by
  have hr : r < 53/2 := by nlinarith
  linarith

theorem main_upper (eps g j a v t rem : ℝ)
    (he : eps = g+j+rem) (ha : 0 ≤ a)
    (hg : g ≤ 5*a/4) (hj : j ≤ v)
    (hr : rem ≤ 2*t*eps/7 + (64 * (53/2) / 28)*a) :
    (1-2*t/7)*eps ≤ v+62*a := by
  linarith

theorem trace_tail (x : ℝ) (hx : 6 ≤ x) :
    0 < 2*x^3/3-x^2-5*(1+x) := by
  have h : 36 ≤ x^2 := by nlinarith
  have hb : 6*x ≤ x^2 := by nlinarith
  nlinarith [mul_nonneg (sq_nonneg x) (sub_nonneg.mpr hx)]

theorem profile_noise (a b c d s : ℝ)
    (ha : |a| + |b| + |c| + |d| ≤ 1.6747) (hs : 0 ≤ s)
    (x y z w : ℝ) (hx : |x| ≤ s) (hy : |y| ≤ s)
    (hz : |z| ≤ s) (hw : |w| ≤ s) :
    |a*x+b*y+c*z+d*w| ≤ 1.6747*s := by
  calc
    _ ≤ |a*x+b*y+c*z| + |d*w| := abs_add_le _ _
    _ ≤ (|a*x+b*y| + |c*z|) + |d*w| := by gcongr; exact abs_add_le _ _
    _ ≤ ((|a*x|+|b*y|)+|c*z|)+|d*w| := by gcongr; exact abs_add_le _ _
    _ ≤ ((|a| *s+|b| *s)+|c| *s)+|d| *s := by
      simp only [abs_mul]
      gcongr
    _ = (|a|+|b|+|c|+|d|)*s := by ring
    _ ≤ _ := mul_le_mul_of_nonneg_right ha hs

theorem signed_mass (x p : ℝ) (hx : 0 ≤ x)
    (hl : -0.112 ≤ p) (hu : p ≤ 0.999) :
    0.001*x ≤ (1-p)*x ∧ (1-p)*x ≤ 1.112*x := by
  constructor <;> nlinarith

end FrozenShells
