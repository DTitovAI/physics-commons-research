import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/- Auxiliary statements for the angular defect and homogeneous tangents. -/
namespace PairContact

theorem deficit (f : ℝ) (e : ℝ) (he : e = 0 ∨ e = 1) :
    max f 0 - e*f = |f| * |(if 0 < f then (1 : ℝ) else 0) - e| := by
  by_cases hf : 0 < f
  · rcases he with rfl|rfl <;> simp [hf, max_eq_left hf.le, abs_of_pos hf]
  · have g : f ≤ 0 := le_of_not_gt hf
    rcases he with rfl|rfl <;> simp [hf, max_eq_right g, abs_of_nonpos g]

theorem moment (a b p q : ℝ) (ha : a < b) (hp : p < q) :
    0 < (a-b)*(p-q) := mul_pos_of_neg_of_neg (by linarith) (by linarith)

theorem vertical (a b ω : ℝ) (h : 2*a+2*b = -2*ω) (h0 : a = 0) :
    b = -ω := by linarith

theorem distinct (ω p : ℝ) (h : 0 < ω) (hp : 0 < p) : 0 < p*ω^2/2 := by positivity

theorem coefficient (K h c R v : ℝ) (hh : 0 ≤ h)
    (ha : K ≤ c) (he : |v - h*K| ≤ R) : v ≤ h*c + R := by
  nlinarith [(abs_le.mp he).2, mul_le_mul_of_nonneg_left ha hh]

end PairContact
