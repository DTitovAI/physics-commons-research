import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.NoncommRing

/- Scalar and ring parts of the canonical particle estimates. -/
namespace Transfers

theorem transfer_gap (x y p : ℝ) :
    ((x-p)*(x-p-1)+(y+p)*(y+p-1)-x*(x-1)-y*(y-1))/2 =
    p*(y-x+p) := by ring

theorem equilibrium_step (x y : ℝ) (hx : 0 < x) (hy : 0 < y) :
    x-y ≤ x * Real.log (x/y) := by
  have h := Real.log_le_sub_one_of_pos (div_pos hy hx)
  rw [← inv_div, Real.log_inv, inv_div] at h
  have h' := mul_le_mul_of_nonneg_left h hx.le
  have eq : x*(y/x-1) = y-x := by field_simp
  rw [eq] at h'
  linarith

theorem quartic_difference (x y s : ℝ) :
    ((x+1+s)^4-(x+s)^4)-((y+1+s)^4-(y+s)^4) =
    (x-y)*(4*((x+s)^2+(x+s)*(y+s)+(y+s)^2)+6*(x+y+2*s)+4) := by
  ring

/-- The denominator is only used away from the driven resonances. -/
theorem harmonic (u w f j : ℝ) (hw : u+w ≠ 0) :
    (u+w)*(-(j*f)*(u/(u+w))) + j*(u*f) = 0 := by
  field_simp
  ring

theorem leibniz {R : Type*} [Ring R] (A B c : R) :
    A*(B*c)-(B*c)*A = (A*B-B*A)*c+B*(A*c-c*A) := by noncomm_ring

theorem dimer_entry (U J b : ℝ) :
    -U * (-2*U^2*b) + 4*J*(8*J*U*b-2*U*b^2) =
    2*U*b*(U^2+16*J^2-4*J*b) := by ring

theorem dimer_positive (U J b : ℝ) (hj : 0 < J)
    (hb : b < J) : 0 < U^2+16*J^2-4*J*b := by
  nlinarith [mul_pos hj (sub_pos.mpr hb), sq_nonneg U, mul_pos hj hj]

theorem absorb (E a r : ℝ) (hE : 0 ≤ E) (h : E ≤ a + r*E)
    (hr : r ≤ 1/2) : E ≤ 2*a := by
  nlinarith [mul_le_mul_of_nonneg_right hr hE]

end Transfers
