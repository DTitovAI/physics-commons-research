import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

namespace SlowSpectralWeight

/-- Split a conserved-density proxy into low and high frequencies. All
    inner products are real parts, so the lemma also applies to a complex
    operator space with its underlying real Hilbert structure. -/
theorem projection_estimate {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℝ H]
    (a e lowA lowE highE : H) (err : ℝ)
    (a_unit : ‖a‖ = 1) (overlap : inner ℝ a e = 1)
    (split : e = lowE+highE)
    (spectrally_orthogonal : inner ℝ a lowE = inner ℝ lowA lowE)
    (high_norm : ‖highE‖ ≤ err) :
    1-err ≤ ‖lowA‖*‖lowE‖ := by
  have hs : inner ℝ lowA lowE + inner ℝ a highE = 1 := by
    rw [split,inner_add_right,spectrally_orthogonal] at overlap
    exact overlap
  have hh := real_inner_le_norm a highE
  rw [a_unit,one_mul] at hh
  linarith [real_inner_le_norm lowA lowE]

/-- Spectral mass bound in a momentum sector, squared after division by
    the static density norm sqrt(3). -/
theorem square_bound (x c s : ℝ) (hx : 0 ≤ x) (hc : 0 ≤ c)
    (hs : 0 ≤ s) (hss : s*s = 3) (h : x ≤ c*s) :
    x*x/3 ≤ c*c := by
  have hsq := mul_nonneg (sub_nonneg.mpr h) (show 0 ≤ c*s+x by positivity)
  have heq : c*s*(c*s) = 3*(c*c) := by
    calc c*s*(c*s) = (c*c)*(s*s) := by ring
         _ = 3*(c*c) := by rw [hss]; ring
  nlinarith

end SlowSpectralWeight

#print axioms SlowSpectralWeight.projection_estimate
#print axioms SlowSpectralWeight.square_bound
