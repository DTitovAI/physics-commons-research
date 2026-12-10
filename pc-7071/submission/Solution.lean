import Mathlib.Analysis.SpecificLimits.Basic
import Mathlib.Topology.Order.OrderClosed
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Auxiliary results for the discrete response construction. -/
namespace SharedRecords

open Filter Topology

/-- Some readout can spend w even if all its representative coordinates
are in error by up to e. This is the induction step in the exact response. -/
theorem safe_coordinate {d : ℕ} (hd : 0 < d) (p lower : Fin d → ℝ)
    (w e : ℝ) (err : ∀ i, lower i ≤ p i + e)
    (budget : (d : ℝ) * (w + e) ≤ ∑ i, lower i) :
    ∃ i, w ≤ p i := by
  classical
  by_contra! h
  have nonempty : (Finset.univ : Finset (Fin d)).Nonempty :=
    ⟨⟨0, hd⟩, Finset.mem_univ _⟩
  have hsum : (∑ i, lower i) < ∑ _i : Fin d, (w + e) :=
    Finset.sum_lt_sum_of_nonempty nonempty (fun i _ => by linarith [err i, h i])
  simp at hsum
  linarith

/-- The positive residual budget is still exact after each assigned outcome. -/
theorem spend {d : ℕ} (p : Fin d → ℝ) (j : Fin d) (w : ℝ)
    (hn : ∀ i, 0 ≤ p i) (hj : w ≤ p j) :
    (∀ i, 0 ≤ p i - (if i = j then w else 0)) ∧
      (∑ i, (p i - (if i = j then w else 0))) = (∑ i, p i) - w := by
  constructor
  · intro i
    by_cases h : i = j
    · subst i
      simpa using hj
    · simpa [h] using hn i
  · simp [Finset.sum_sub_distrib]

/-- An arbitrary admissible path exactly recovers each target probability. -/
theorem exact_limit (p r : ℝ) (S : ℕ → ℝ) (hr : 0 ≤ r) (hu : r < 1)
    (hn : ∀ n, 0 ≤ p - S n) (hb : ∀ n, p - S n ≤ r ^ n) :
    Tendsto S atTop (𝓝 p) := by
  have ht : Tendsto (fun n : ℕ => r ^ n) atTop (𝓝 0) :=
    tendsto_pow_atTop_nhds_zero_of_lt_one hr hu
  have hlim : Tendsto (fun n => p - S n) atTop (𝓝 0) :=
    tendsto_of_tendsto_of_tendsto_of_le_of_le tendsto_const_nhds ht hn hb
  have hs := (tendsto_const_nhds (x := p) (f := (atTop : Filter ℕ))).sub hlim
  simpa only [sub_sub_cancel, sub_zero] using hs

/-- For a convergent sequence of distinct preparations, positivity of the
event at the limit implies positivity along that sequence. -/
theorem share_on_sequence {X : Type*} (event : X → ℝ) (x : X) (path : ℕ → X)
    (different : ∀ n, path n ≠ x) (pos : 0 < event x)
    (hc : Tendsto (fun n => event (path n)) atTop (𝓝 (event x))) :
    ∃ y, y ≠ x ∧ 0 < event y := by
  obtain ⟨n, hn⟩ := (hc.eventually (lt_mem_nhds pos)).exists
  exact ⟨path n, different n, hn⟩

/-- After clearing the positive denominator 4d, a net of radius at most
δ/(8d) leaves common preparation mass at least δ/(4d). -/
theorem net_cap_budget (d δ ε : ℝ) (hd : 1 ≤ d) (hε : 0 ≤ ε)
    (hscale : 8*d*ε ≤ δ) : δ ≤ 2*(δ-2*ε)-4*d*ε := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hd) hε]

end SharedRecords

#print axioms SharedRecords.safe_coordinate
#print axioms SharedRecords.spend
#print axioms SharedRecords.exact_limit
#print axioms SharedRecords.share_on_sequence
#print axioms SharedRecords.net_cap_budget
