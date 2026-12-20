import Mathlib.MeasureTheory.Constructions.Pi
import Mathlib.MeasureTheory.Measure.ProbabilityMeasure
import Mathlib.MeasureTheory.Integral.Lebesgue.Add
import Mathlib.Tactic.Linarith

open MeasureTheory
open scoped ENNReal NNReal

namespace PhysicsCommons.PC001815

universe u

/-- The observed probabilities of a finite menu of measurements. -/
structure OperationalTable (k : Nat) where
  copies : Fin k → Nat
  outcomes : Fin k → Nat
  copies_pos : ∀ j, 0 < copies j
  probability : (j : Fin k) → (Fin (copies j) → Bool) → Fin (outcomes j) → NNReal
  normalized : ∀ j word, ∑ label, probability j word label = 1

variable {k : Nat} {table : OperationalTable k}

/-- Independent uses draw from one of two fixed preparation laws. -/
structure OntologicalModel (menu : OperationalTable k) (A : Type u) [MeasurableSpace A] where
  preparation : Bool → ProbabilityMeasure A
  response : (j : Fin k) → Fin (menu.outcomes j) → (Fin (menu.copies j) → A) → ENNReal
  measurable_response : ∀ j label, Measurable (response j label)
  response_normalized : ∀ j z, ∑ label, response j label z = 1

variable {A : Type u} [MeasurableSpace A]

noncomputable def OntologicalModel.predicted (M : OntologicalModel table A) (j : Fin k)
    (bits : Fin (table.copies j) → Bool) (label : Fin (table.outcomes j)) : ENNReal :=
  let law := Measure.pi (fun i ↦ (M.preparation (bits i)).toMeasure)
  ∫⁻ z, M.response j label z ∂law

def OntologicalModel.Fits (M : OntologicalModel table A) (e : NNReal) : Prop :=
  ∀ j bits label, M.predicted j bits label ≤ ↑(table.probability j bits label) + (e : ENNReal) ∧
    ↑(table.probability j bits label) ≤ M.predicted j bits label + (e : ENNReal)

noncomputable def OntologicalModel.overlap (M : OntologicalModel table A) : ENNReal :=
  let common := (M.preparation false).toMeasure ⊓ (M.preparation true).toMeasure
  common Set.univ

private theorem common_product_le {n : Nat} (small large : Fin n → Measure A)
    (hle : ∀ i, small i ≤ large i) : Measure.pi small ≤ Measure.pi large := by
  have hout : (OuterMeasure.pi fun i ↦ (small i).toOuterMeasure) ≤
      (OuterMeasure.pi fun i ↦ (large i).toOuterMeasure) := by
    apply OuterMeasure.le_pi.mpr
    intro box _
    exact (OuterMeasure.pi_pi_le _ box).trans (Finset.prod_le_prod fun i _ ↦ hle i (box i))
  apply Measure.le_iff.mpr
  intro s hs
  simp only [Measure.pi, toMeasure_apply _ _ hs]
  exact hout s

/-- Under independent preparation the common mass to the power of the copy count
is bounded by the observed exclusion errors and the measurement precision. -/
theorem finite_precision_overlap_bound (M : OntologicalModel table A) (err : NNReal)
    (consistent : M.Fits err) (j : Fin k) :
    M.overlap ^ table.copies j ≤
      (∑ o : Fin (table.outcomes j), ⨅ bits : Fin (table.copies j) → Bool,
        (table.probability j bits o : ENNReal)) + (table.outcomes j : ENNReal) * err := by
  classical
  let common : Measure A := (M.preparation false).toMeasure ⊓ (M.preparation true).toMeasure
  have dom (b : Bool) : common ≤ (M.preparation b).toMeasure := by
    cases b
    · exact inf_le_left
    · exact inf_le_right
  let : IsFiniteMeasure common := isFiniteMeasure_of_le _ (dom false)
  let joined := Measure.pi (fun _ : Fin (table.copies j) ↦ common)
  have mass : joined Set.univ = M.overlap ^ table.copies j := by
    simp [joined, Measure.pi_univ, OntologicalModel.overlap, common]
  have perOutcome (o : Fin (table.outcomes j)) :
      (∫⁻ z, M.response j o z ∂joined) ≤
      (⨅ bits, (table.probability j bits o : ENNReal)) + (err : ENNReal) := by
    let observed := fun bits ↦ (table.probability j bits o : ENNReal)
    obtain ⟨x, _, lowest⟩ := Finset.exists_min_image Finset.univ observed Finset.univ_nonempty
    have hmin : observed x ≤ ⨅ bits, observed bits :=
      le_iInf fun bits ↦ lowest bits (Finset.mem_univ _)
    have hdom := common_product_le (fun _ ↦ common)
      (fun i ↦ (M.preparation (x i)).toMeasure) (fun i ↦ dom (x i))
    calc
      _ ≤ M.predicted j x o := lintegral_mono' hdom (fun _ ↦ le_rfl)
      _ ≤ observed x + (err : ENNReal) := (consistent j x o).1
      _ ≤ _ := add_le_add hmin le_rfl
  calc
    _ = ∫⁻ z, (1 : ENNReal) ∂joined := by rw [← mass]; simp
    _ = ∫⁻ z, ∑ o, M.response j o z ∂joined := by simp only [M.response_normalized]
    _ = ∑ o, ∫⁻ z, M.response j o z ∂joined :=
      lintegral_finsetSum _ (fun o _ ↦ M.measurable_response j o)
    _ ≤ ∑ o : Fin (table.outcomes j), ((⨅ bits, (table.probability j bits o : ENNReal)) +
        (err : ENNReal)) := Finset.sum_le_sum fun o _ ↦ perOutcome o
    _ = _ := by simp [Finset.sum_add_distrib, nsmul_eq_mul]

end PhysicsCommons.PC001815

namespace XorOverlap

/-- Fourier elimination for the four residual cell capacities, after subtracting
the doubly erased contribution. This is the algebraic step behind the sharp formula. -/
theorem cell_capacity_iff (a b c d t : ℝ) (time : 0 ≤ t) :
    (∃ u v : ℝ, 0 ≤ u ∧ u ≤ t ∧ 0 ≤ v ∧ v ≤ t ∧
      u+v ≤ a ∧ u+(t-v) ≤ b ∧ (t-u)+v ≤ c ∧ (t-u)+(t-v) ≤ d) ↔
    (0 ≤ a ∧ 0 ≤ b ∧ 0 ≤ c ∧ 0 ≤ d ∧
     2*t ≤ a+d ∧ 2*t ≤ b+c ∧ t ≤ a+b ∧ t ≤ a+c ∧ t ≤ b+d ∧ t ≤ c+d) := by
  constructor
  · rintro ⟨u, v, hu, hut, hv, hvt, ha, hb, hc, hd⟩
    repeat' apply And.intro
    all_goals linarith
  · rintro ⟨ha,hb,hc,hd,had,hbc,hab,hac,hbd,hcd⟩
    let u := max (max 0 (t-c)) (max (t-d) ((3*t-c-d)/2))
    have hu : 0 ≤ u ∧ t-c ≤ u ∧ t-d ≤ u ∧ (3*t-c-d)/2 ≤ u := by
      dsimp [u]
      exact ⟨(le_max_left _ _).trans (le_max_left _ _),
        (le_max_right _ _).trans (le_max_left _ _),
        (le_max_left _ _).trans (le_max_right _ _), (le_max_right _ _).trans (le_max_right _ _)⟩
    obtain ⟨hu0,hu1,hu2,hu3⟩ := hu
    have hUpper : u ≤ t ∧ u ≤ a ∧ u ≤ b ∧ u ≤ (a+b-t)/2 := by
      dsimp [u]
      simp only [max_le_iff]
      repeat' apply And.intro
      all_goals linarith
    obtain ⟨hut,hua,hub,huab⟩ := hUpper
    let v := max 0 (max (u+t-b) (2*t-d-u))
    have hv0 : 0 ≤ v := le_max_left _ _
    have hv1 : u+t-b ≤ v := (le_max_left _ _).trans (le_max_right _ _)
    have hv2 : 2*t-d-u ≤ v := (le_max_right _ _).trans (le_max_right _ _)
    have hV : v ≤ t ∧ v ≤ a-u ∧ v ≤ c-t+u := by
      dsimp only [v]
      simp only [max_le_iff]
      repeat' apply And.intro
      all_goals linarith
    obtain ⟨hvt,hva,hvc⟩ := hV
    exact ⟨u,v,hu0,hut,hv0,hvt,by linarith,by linarith,by linarith,by linarith⟩

private theorem le_sum_min_iff (l a b c d : ℝ) :
    l ≤ min a d + min b c ↔ l ≤ a+b ∧ l ≤ a+c ∧ l ≤ d+b ∧ l ≤ d+c := by
  constructor
  · intro h
    exact ⟨h.trans (add_le_add (min_le_left _ _) (min_le_left _ _)),
           h.trans (add_le_add (min_le_left _ _) (min_le_right _ _)),
           h.trans (add_le_add (min_le_right _ _) (min_le_left _ _)),
           h.trans (add_le_add (min_le_right _ _) (min_le_right _ _))⟩
  · rintro ⟨hab,hac,hdb,hdc⟩
    rcases le_total a d with had | hda <;> rcases le_total b c with hbc | hcb
    · simpa only [min_eq_left had, min_eq_left hbc] using hab
    · simpa only [min_eq_left had, min_eq_right hcb] using hac
    · simpa only [min_eq_right hda, min_eq_left hbc] using hdb
    · simpa only [min_eq_right hda, min_eq_right hcb] using hdc

/-- Sharp overlap feasibility for every normalized XOR table, including boundary
cases. Taking square roots of the three cuts gives formula (3) in the paper. -/
theorem sharp_overlap_test (a b c d q : ℝ) (sumOne : a+b+c+d=1) (q0 : 0 ≤ q) (q1 : q ≤ 1) :
    let h := q^2/4
    let t := q*(1-q)/2
    (∃ u v : ℝ, 0 ≤ u ∧ u ≤ t ∧ 0 ≤ v ∧ v ≤ t ∧
      u+v ≤ a-h ∧ u+(t-v) ≤ b-h ∧ (t-u)+v ≤ c-h ∧ (t-u)+(t-v) ≤ d-h) ↔
    (q^2/4 ≤ min (min a d) (min b c) ∧ q/2 ≤ min a d + min b c ∧
      |a+d-b-c| ≤ (1-q)^2) := by
  dsimp only
  rw [cell_capacity_iff _ _ _ _ _ (div_nonneg (mul_nonneg q0 (sub_nonneg.mpr q1)) (by norm_num))]
  simp only [le_min_iff, le_sum_min_iff, abs_le]
  constructor
  · rintro ⟨ha,hb,hc,hd,had,hbc,hab,hac,hbd,hcd⟩
    repeat' apply And.intro
    all_goals nlinarith
  · rintro ⟨⟨⟨ha,hd⟩,⟨hb,hc⟩⟩,⟨hab,hac,hdb,hdc⟩,hp,hn⟩
    repeat' apply And.intro
    all_goals nlinarith

end XorOverlap

#print axioms PhysicsCommons.PC001815.finite_precision_overlap_bound
#print axioms XorOverlap.cell_capacity_iff
#print axioms XorOverlap.sharp_overlap_test

/- The material above is the author's original PC-1815 Lean submission,
issue 380. The following finite inequalities accompany the extension.
The measured-space reduction and its attaining lift are in the written proof. -/
namespace DependentTests

/-- Moving an ideal exclusion experiment by a separate TV budget per input. -/
theorem exclusion_under_drift {ι : Type} [Fintype ι]
    (base obs delta : ι → ℝ) (w : ℝ) (n : ℕ)
    (common : w^n ≤ ∑ i, base i)
    (drift : ∀ i, base i ≤ obs i + delta i) :
    w^n ≤ (∑ i, obs i) + ∑ i, delta i := by
  rw [← Finset.sum_add_distrib]
  exact common.trans (Finset.sum_le_sum (fun i _ => drift i))

/-- Compare the total correct guessing mass with the product optimum.
Here miss is a per-input readout error bound and keep is the product optimum. -/
theorem decoding_under_drift {ι : Type} [Fintype ι] [Nonempty ι]
    (base obs : ι → ℝ) (miss delta keep : ℝ)
    (accuracy : ∀ i, 1 - miss ≤ obs i)
    (drift : ∀ i, obs i ≤ base i + delta)
    (ceiling : (∑ i, base i) ≤ (Fintype.card ι : ℝ) * keep) :
    1 - miss - keep ≤ delta := by
  have h : (∑ _i : ι, (1 - miss)) ≤ ∑ i, (base i + delta) :=
    Finset.sum_le_sum (fun i _ => (accuracy i).trans (drift i))
  rw [Finset.sum_add_distrib] at h
  simp only [Finset.sum_const, Finset.card_univ, nsmul_eq_mul] at h
  have hp : (0 : ℝ) < (Fintype.card ι : ℝ) := by
    exact_mod_cast Fintype.card_pos
  have h' : (Fintype.card ι : ℝ) * (1 - miss - keep) ≤ (Fintype.card ι : ℝ) * delta := by
    rw [mul_sub]
    linarith only [h, ceiling]
  exact le_of_mul_le_mul_left h' hp

end DependentTests

#print axioms DependentTests.exclusion_under_drift
#print axioms DependentTests.decoding_under_drift
