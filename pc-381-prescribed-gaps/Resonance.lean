import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/- Finite scalar steps of the bracketing and marker arguments. -/
namespace Resonance

theorem square_identity (d u s m c : ℝ) (hd : d ≠ 0) :
    d * u^2 - 2*s*m*c*u =
      d*(u - s*m*c/d)^2 - (s*m*c)^2/d := by
  field_simp
  ring

theorem opposite_signs (a s m : ℝ) (hs : 0 < s) (hm : m ≠ 0) :
    0*a - (-s*m)*(-s*m) < 0 := by
  have h : 0 < (s*m)^2 := sq_pos_of_ne_zero (mul_ne_zero hs.ne' hm)
  nlinarith

theorem pole_no_kernel (a s m u c : ℝ) (hs : 0 < s) (hm : m ≠ 0)
    (h1 : -s*m*c = 0) (h2 : -s*m*u + a*c = 0) :
    u = 0 ∧ c = 0 := by
  have h : -s*m ≠ 0 := mul_ne_zero (neg_ne_zero.mpr hs.ne') hm
  have hc : c = 0 := (mul_eq_zero.mp h1).resolve_left h
  rw [hc, mul_zero, add_zero] at h2
  exact ⟨(mul_eq_zero.mp h2).resolve_left h, hc⟩

theorem marker_test (r delta mass c : ℝ) (hm : 0 < mass)
    (small : (2*c*delta)^2 < r)
    (lower : r * mass ≤ (2*c*delta)^2 * mass) : False := by
  exact (not_lt_of_ge lower) (mul_lt_mul_of_pos_right small hm)

theorem radius_squeeze (eta u t : ℝ) (hp : 0 < eta) (hu : 0 < u)
    (h : eta * u ≤ t) : 0 < t :=
  lt_of_lt_of_le (mul_pos hp hu) h

end Resonance
#print axioms Resonance.square_identity
#print axioms Resonance.opposite_signs
#print axioms Resonance.pole_no_kernel
#print axioms Resonance.marker_test
#print axioms Resonance.radius_squeeze
