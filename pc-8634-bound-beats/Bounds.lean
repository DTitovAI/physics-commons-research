import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/- Scalar steps for the finite-horizon estimate and sector splitting. -/
namespace Contact

theorem bootstrap (F K a : ℝ) (h : F ≤ K+a*K*F)
    (hs : a*K < 1) : F ≤ K/(1-a*K) := by
  apply (le_div_iff₀ (sub_pos.mpr hs)).mpr
  linarith

theorem shift (r u m : ℝ) (hq : m*r^2+u*r-1=0) :
    (u+(m+1)*r)*r = r^2+1 := by linarith

theorem gap_square (r s u m : ℝ) (hr : m*r^2+u*r-1=0)
    (h : m*(r+s) = -u) :
    (m*(r-s))^2 = u^2+4*m := by
  rw [show m*(r-s) = 2*m*r+u by linarith]
  linarith only [congrArg (fun x : ℝ => 4*m*x) hr]

theorem splitting (u m : ℝ) (h : u ≠ 0) : u^2+4*m > 4*m := by
  linarith [sq_pos_of_ne_zero h]

theorem normalization (m w : ℝ) (hm : 1 < m) (hw : 2*m*w=m-1) :
    w + w*(m+1)/(m-1) = 1 := by
  rw [← eq_sub_iff_add_eq', div_eq_iff (ne_of_gt (sub_pos.mpr hm))]
  linarith

theorem sign (b c : ℝ) (h : 0 < b) (k : c < 0) : b*c < 0 :=
  mul_neg_of_pos_of_neg h k
end Contact
