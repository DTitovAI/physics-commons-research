import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace GHZFidelity

/-- The two-positive-coordinate endpoint in the single-branch bound. -/
theorem two_coordinates (a : ℝ) (ha : a ≤ 1) :
    (1+a)*(1-a+a^2/2) ≤ 1 := by
  nlinarith [mul_nonneg (sq_nonneg a) (sub_nonneg.mpr ha)]

/-- The all-size interference estimate fits inside the rational deficit. -/
theorem vacuum_ceiling (t u : ℝ) (ht : 0 ≤ t) (hupper : t ≤ 1/4) (hu : u ≤ 2*t/9) :
    3/(2*(2+t)) + u ≤ 3/4 := by
  have hd : 0 < 2*(2+t) := by linarith
  have hsq := mul_nonneg ht (sub_nonneg.mpr hupper)
  have hbase : 3/(2*(2+t)) ≤ 3/4 - 2*t/9 := by
    apply (div_le_iff₀ hd).mpr
    nlinarith
  linarith

/-- Trace normalization for one odd packet and any photon number. -/
theorem one_tag (N s m d total err : ℝ) (hN : 1 ≤ N) (hs : 0 ≤ s) (hs' : s ≤ 1)
    (ht : 0 < total) (hprob : total = s*m + (1-s)*d)
    (herase : m ≤ N*d) (herr : (1-s)*d/4 ≤ err) :
    (1-s)/(4*(1+(N-1)*s)) ≤ err/total := by
  have hden := mul_nonneg (sub_nonneg.mpr hN) hs
  have hd : 0 < 4*(1+(N-1)*s) := by linarith
  apply (div_le_div_iff₀ hd ht).mpr
  have hnorm : total ≤ (1+(N-1)*s)*d := by
    nlinarith [mul_nonneg hs (sub_nonneg.mpr herase)]
  have h1 := mul_le_mul_of_nonneg_left hnorm (sub_nonneg.mpr hs')
  have h2 := mul_le_mul_of_nonneg_right herr (le_of_lt hd)
  nlinarith only [h1,h2]

/-- The overlap condition for 90% fidelity in the explicit cyclic source. -/
theorem cyclic_ninety (n s : ℝ) (hn : 2 ≤ n) (hs : s ≤ 1) :
    9/10 ≤ (3+5*s)/(2*(n+3-(n-1)*s)) ↔ 1-s ≤ 4/(9*n+16) := by
  have h := mul_nonneg (show 0 ≤ n-1 by linarith) (sub_nonneg.mpr hs)
  have hd : 0 < 2*(n+3-(n-1)*s) := by nlinarith
  have he : 0 < 9*n+16 := by linarith
  rw [le_div_iff₀ hd, le_div_iff₀ he]
  constructor <;> intro hbound <;> nlinarith only [hbound]

end GHZFidelity
#print axioms GHZFidelity.two_coordinates
#print axioms GHZFidelity.vacuum_ceiling
#print axioms GHZFidelity.one_tag
#print axioms GHZFidelity.cyclic_ninety
