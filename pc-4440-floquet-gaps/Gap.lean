import Mathlib.Analysis.Real.Sqrt
import Mathlib.Data.Fintype.Card
import Mathlib.Data.Fintype.Fin
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace FloquetSpacing

theorem polarization (z a : ℝ) (hz : z = 1 ∨ z = -1)
    (h : |a-z| < 1/4) : 3/4 < |a| := by
  rcases abs_lt.mp h with ⟨hl, hh⟩
  rcases hz with hz | hz
  · subst z
    linarith [le_abs_self a]
  · subst z
    linarith [neg_le_abs a]

theorem countViolations {n : ℕ} (a : Fin n → ℝ)
    (h : ∀ i, 3/4 < |a i|) :
    (Finset.univ.filter (fun i : Fin n => 1/2 < |a i|)).card = n := by
  have hfilter : (Finset.univ.filter (fun i : Fin n => 1/2 < |a i|)) = Finset.univ := by
    ext i
    simpa using (show (1/2 : ℝ) < |a i| by linarith [h i])
  rw [hfilter, Finset.card_univ, Fintype.card_fin]

theorem seam (a last delta : ℝ) :
    delta*(a+1) - delta*(a+last) = delta*(1-last) := by ring

theorem shiftGap (x y u v e : ℝ) (hu : |u| ≤ e) (hv : |v| ≤ e) :
    |((y+v)-(x+u))-(y-x)| ≤ 2*e := by
  have eq : ((y+v)-(x+u))-(y-x) = v + (-u) := by ring
  rw [eq]
  calc
    |v + -u| ≤ |v| + |-u| := abs_add_le _ _
    _ ≤ 2*e := by rw [abs_neg]; linarith

end FloquetSpacing
