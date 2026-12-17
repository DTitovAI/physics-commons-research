import Mathlib.Analysis.Normed.Group.Lemmas
import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.GCongr
import Mathlib.Tactic.Ring

/- Auxiliary inequalities. Entropy, the forest and the Schmidt decomposition are in proof.md. -/
namespace RareSector

theorem edge (a b e c : ℝ)
    (he : 0 < e) (ha : e ≤ a) (hb : e ≤ b) (hc : c^2 ≤ 1) :
    e^2 / 2 ≤ 1 / (1 / b^2 + c^2 / a^2) := by
  have ha' : 0 < a := by linarith
  have hb' : 0 < b := by linarith
  have hp : 0 < 1 / b^2 + c^2 / a^2 := by positivity
  have x : e^2 / b^2 ≤ 1 := (div_le_one (by positivity)).2 (by nlinarith)
  have y : e^2 * c^2 / a^2 ≤ 1 := by
    apply (div_le_one (by positivity)).2
    calc
      _ ≤ e^2 * 1 := by gcongr
      _ ≤ a^2 := by nlinarith
  apply (le_div_iff₀ hp).2
  calc
    _ = (e^2 / b^2 + e^2 * c^2 / a^2) / 2 := by ring
    _ ≤ 1 := by linarith

theorem error_telescope {E : Type*} [NormedAddCommGroup E]
    (d : ℕ) (f : ℕ → E) :
    ‖∑ i ∈ Finset.range d, f i‖^2 ≤ (d:ℝ) * ∑ i ∈ Finset.range d, ‖f i‖^2 := by
  calc
    _ ≤ (∑ i ∈ Finset.range d, ‖f i‖)^2 := by
      gcongr
      exact norm_sum_le _ _
    _ ≤ _ := by
      simpa using Finset.sum_mul_sq_le_sq_mul_sq (Finset.range d)
        (fun _ => (1:ℝ)) (fun i => ‖f i‖)

theorem rank_fraction (p w r err : ℝ) (hw : 0 < w)
    (hp : w/2 ≤ p) (hcut : p*(1-r) ≤ err^2) (hacc : err^2 ≤ w/4) :
    1/2 ≤ r := by
  by_contra! h
  have : 0 < p := by linarith
  nlinarith

theorem clock (m : ℕ) :
    m + 1 + (∑ i ∈ Finset.range m, (4*(i+1)+1)) = 2*m^2 + 4*m + 1 := by
  induction m with
  | zero => simp
  | succ m ih =>
    rw [Finset.sum_range_succ]
    nlinarith

end RareSector
