import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

/- Supplementary real algebra. No claims about formalization of the
random matrix limit, inequalities of integrals or Weyl continuity. -/
namespace Microscopic

-- Freedom in the auxiliary time, with the microscopic state held fixed.
theorem retime (b h L V : ℝ) (hb : 0 < b) (hh : b ≤ h) (hL : 0 < L) :
    b*(V^2*L/(b+L)) ≤ h*(V^2*L/(h+L)) := by
  have hp : 0 < h := lt_of_lt_of_le hb hh
  rw [← mul_div_assoc, ← mul_div_assoc, div_le_div_iff₀ (by positivity) (by positivity)]
  linarith only [mul_nonneg (sq_nonneg (V*L)) (sub_nonneg.mpr hh)]

-- In (C2) x = sinh r, y = cosh r, u = sin(theta)^2.
theorem diagonal (x y u : ℝ) (hx : 0 < x) (hu : 0 ≤ u) :
    y/x - x*y/(x^2+u) = y*u/(x*(x^2+u)) := by
  have hd : 0 < x^2+u := by positivity
  field_simp
  ring

-- Reduction (D3) to (A1). K1 is the single-weight integral.
theorem midpoint (p b C V D K1 K2 : ℝ) (hp : 0 < p) (hb : 0 < b) (hc : 0 < C)
    (h1 : C*V^2 ≤ (p/b)*K1) (h2 : K1 ≤ p*K2) (h3 : C*D = p*K2) :
    (b/p)*V^2 ≤ D := by
  rw [div_mul_eq_mul_div, div_le_iff₀ hp]
  have h4 : C*V^2 ≤ (p/b)*(C*D) :=
    le_trans h1 (mul_le_mul_of_nonneg_left (by linarith only [h2,h3]) (by positivity))
  rw [div_mul_eq_mul_div, le_div_iff₀ hb] at h4
  apply (mul_le_mul_iff_right₀ hc).mp
  linarith only [h4]

-- (S9), with A the RMS frequency and e the exponential constant.
theorem cut_lower (e A u m : ℝ) (he : 0 < e) (ha : 0 < A)
    (hl : 3/(2*e*A) ≤ m) (hu : m ≤ 2*u) : 3/(4*e*A) ≤ u := by
  rw [div_le_iff₀ (by positivity)] at hl ⊢
  linarith only [hl,mul_le_mul_of_nonneg_right hu (show 0 ≤ e*A by positivity)]

-- Strict finite-order heat cut gap in (H9).
theorem heat_gap (k : ℝ) (hk : 0 < k) :
    8*k*(k+1)^2 < (2*k+1)^2*(2*k+3) := by
  linarith only [sq_nonneg k,hk]

theorem heat_step (k : ℝ) (hk : 1 ≤ k) :
    (3*k/((2*k-1)*(2*k+1))) * ((2*k-1)*(2*k+2))/(2*k*(2*k+3)) =
    3*(k+1)/((2*k+1)*(2*k+3)) := by
  have hp : 0 < k := by linarith
  have hm : 2*k-1 ≠ 0 := by linarith
  rw [div_eq_div_iff (by positivity) (by positivity), div_mul_eq_mul_div,
    div_mul_eq_mul_div, div_eq_iff (mul_ne_zero hm (by positivity))]
  ring

end Microscopic
