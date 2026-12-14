import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

open MeasureTheory Filter Topology

namespace SignedIteration

/-- A source slice with the observation fixed. -/
noncomputable def slice (a z Q : ℝ) (L P : ℝ → ℝ) (s : ℝ) : ℝ :=
  Real.exp (-a*s) * (L s + z - Q * (1 + P s))

/-- The derivative of the moving upper limit, before angular integration. -/
theorem source_slice (a z Q h : ℝ) (L P : ℝ → ℝ)
    (hi : IntervalIntegrable (slice a z Q L P) volume 0 h)
    (hm : StronglyMeasurableAtFilter (slice a z Q L P) (𝓝 h))
    (hc : ContinuousAt (slice a z Q L P) h) :
    HasDerivAt (fun u => ∫ s in (0 : ℝ)..u, slice a z Q L P s)
      (Real.exp (-a*h) * ((L h - Q * P h) + (z-Q))) h := by
  rw [show Real.exp (-a*h) * ((L h - Q * P h) + (z-Q)) =
      slice a z Q L P h by unfold slice; ring]
  exact intervalIntegral.integral_hasDerivAt_right hi hm hc

theorem missing_offset (a z : ℝ) (ha : 0 < a) (hz : 0 < z) :
    (1 - Real.exp (-a*z))/a < z := by
  have h := Real.add_one_lt_exp (mul_ne_zero (neg_ne_zero.mpr ha.ne') hz.ne')
  apply (div_lt_iff₀ ha).2
  linarith

theorem strict_omission (a h z Q : ℝ) (hz : Q < z) :
    0 < Real.exp (-a*h)*(z-Q) :=
  mul_pos (Real.exp_pos _) (sub_pos.mpr hz)

/-- A pole cell has an integrated upper bound but only a pointwise lower bound. -/
theorem floor_deviation (v l : ℝ) (h : l ≤ v) :
    |v-l| = v-l := abs_of_nonneg (sub_nonneg.mpr h)

section
variable {E : Type*} [AddCommGroup E] [Module ℝ E]

/-- v 0 is the newest state, v 1 the preceding one, and so on.
    Power before absolute value, with errors observed by the same row. -/
theorem signed_unroll (K : Module.End ℝ E) (q : E →ₗ[ℝ] ℝ)
    (v : ℕ → E) (b : ℕ → ℝ) (n : ℕ)
    (he : ∀ j < n, |q ((K^j) (v j - K (v (j+1))))| ≤ b j) :
    |q (v 0)| ≤ |q ((K^n) (v n))| + ∑ j ∈ Finset.range n, b j := by
  induction n with
  | zero => simp
  | succ n ih =>
    have prev := ih (fun j hj => he j (Nat.lt_succ_of_lt hj))
    have last := he n (Nat.lt_succ_self n)
    rw [map_sub, map_sub] at last
    rw [pow_succ, Module.End.mul_apply, Finset.sum_range_succ]
    linarith [(abs_le.mp last).1, (abs_le.mp last).2,
      le_abs_self (q ((K^n) (K (v (n+1))))),
      neg_le_abs (q ((K^n) (K (v (n+1))))),
      abs_sub_abs_le_abs_sub (q ((K^n) (v n))) (q ((K^n) (K (v (n+1)))))]
end

theorem endpoint_signs (r : ℝ) (h : |r| ≤ 0.98) :
    0 < r - (-1) ∧ r-1 < 0 := by
  obtain ⟨hl,hu⟩ := abs_le.mp h
  constructor <;> linarith

theorem rolling_block (s : ℕ → ℝ) (r : ℝ) (hl : r ≤ 1)
    (hs : ∀ n : ℕ, ∀ M : ℝ, 0 ≤ M →
      (∀ j : ℕ, j < 10 → s (n+j) ≤ M) → s (n+10) ≤ r*M)
    (m : ℝ) (hm : 0 ≤ m) (hstart : ∀ j : ℕ, j < 10 → s j ≤ m) :
    ∀ j : ℕ, s (10+j) ≤ r*m := by
  intro j
  have all : ∀ n : ℕ, s n ≤ m := by
    intro n
    induction n using Nat.strong_induction_on with
    | h n ih =>
      by_cases h : n < 10
      · exact hstart n h
      have step := hs (n-10) m hm (fun k hk => ih (n-10+k) (by omega))
      rw [Nat.sub_add_cancel (by omega : 10 ≤ n)] at step
      exact step.trans (mul_le_of_le_one_left hm hl)
  rw [Nat.add_comm]
  exact hs j m hm (fun k _ => all _)

theorem tip_losses (l : ℝ) (hl : 0 ≤ l) :
    0.97 + 0.057*l - 0.00000475 - 0.0000011*(32+1.44*l) >
      1.014*(0.33+0.042*l+0.00004) ∧
    0.97 + 0.057*l - 0.00000475 - 0.0000011*(32+1.44*l)
      - 0.01*(32+1.44*l+0.0000044) > (1+l)/16000 := by
  constructor <;> linarith

theorem bulk_allowance :
    ((0.0000011 + 0.00011 : ℝ)*2.2 + 0.00000035/0.003)/(1-0.00011) < 0.0004 ∧
    (1.014 : ℝ)/(1-0.00011)*(0.008+0.00004/0.003) < 0.022 ∧
    (0.0004 : ℝ)+1/(16000*0.00299) < 0.024 := by norm_num

end SignedIteration
