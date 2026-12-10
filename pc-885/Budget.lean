import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/- The scalar part of the model. The quantum input is trace-norm
   contraction after a measurement whose outcome is retained. -/
namespace SequentialOverlap

noncomputable def capacity (a b d : ℝ) : ℝ := (a + b - d) / 2

theorem capacity_feasible {a b d : ℝ} (h₁ : d ≤ a+b)
    (h₂ : a-b ≤ d) (h₃ : b-a ≤ d) :
    0 ≤ capacity a b d ∧ capacity a b d ≤ a ∧ capacity a b d ≤ b := by
  unfold capacity
  constructor
  · linarith
  · constructor <;> linarith

theorem capacity_children {ι : Type*} [Fintype ι]
    (a b d : ι → ℝ) (D : ℝ) (h : ∑ i, d i ≤ D) :
    capacity (∑ i, a i) (∑ i, b i) D ≤ ∑ i, capacity (a i) (b i) (d i) := by
  simp only [capacity, div_eq_mul_inv, ← Finset.sum_mul,
    Finset.sum_sub_distrib, Finset.sum_add_distrib]
  linarith

/-- Subtract a trace budget which is conserved over the outcomes and
    take the positive part, as in the uniform pure-state neighborhoods. -/
theorem patch_children {ι : Type*} [Fintype ι] (c y : ι → ℝ)
    (C η : ℝ) (h : C ≤ ∑ i, c i) :
    max 0 (C - η*(∑ i, y i)) ≤ ∑ i, max 0 (c i - η*y i) := by
  apply max_le
  · exact Finset.sum_nonneg (fun i _ => le_max_left _ _)
  · have h' : ∑ i, (c i - η*y i) ≤ ∑ i, max 0 (c i - η*y i) :=
      Finset.sum_le_sum (fun i _ => le_max_right _ _)
    rw [Finset.sum_sub_distrib, ← Finset.mul_sum] at h'
    linarith

theorem patch_dominated {a traceR penalty : ℝ} (h₁ : 0 ≤ traceR)
    (h₂ : a - penalty ≤ traceR) : max 0 (a-penalty) ≤ traceR :=
  max_le h₁ h₂

noncomputable def allocate (s H c : ℝ) : ℝ := (s / H) * c

theorem allocation {ι : Type*} [Fintype ι] (c : ι → ℝ) (s : ℝ)
    (hc : ∀ i, 0 ≤ c i) (hs : 0 ≤ s) (h : s ≤ ∑ i, c i) :
    (∑ i, allocate s (∑ j, c j) (c i)) = s ∧
    (∀ i, 0 ≤ allocate s (∑ j, c j) (c i) ∧ allocate s (∑ j, c j) (c i) ≤ c i) := by
  let H := ∑ i, c i
  have hH : 0 ≤ H := Finset.sum_nonneg (fun i _ => hc i)
  change s ≤ H at h
  change (∑ i, (s / H) * c i) = s ∧ ∀ i, 0 ≤ s / H * c i ∧ s / H * c i ≤ c i
  by_cases hz : H = 0
  · have hs0 : s = 0 := le_antisymm (h.trans hz.le) hs
    simp [hs0, hc]
  · have hp : 0 < H := lt_of_le_of_ne hH (Ne.symm hz)
    constructor
    · rw [← Finset.mul_sum]
      change (s / H) * H = s
      exact div_mul_cancel₀ s hz
    · intro i
      have hr : s / H ≤ 1 := (div_le_iff₀ hp).2 (by simpa using h)
      exact ⟨mul_nonneg (div_nonneg hs hH) (hc i),
        by simpa using mul_le_mul_of_nonneg_right hr (hc i)⟩

/-- A zero-mass current tag has only zero-mass children. This version
    covers histories containing projectors of zero Born probability. -/
theorem propagate (m child : ℝ) (hc : 0 ≤ child) (hle : child ≤ m) :
    m * (child / m) = child := by
  by_cases hz : m = 0
  · have : child = 0 := le_antisymm (hle.trans hz.le) hc
    simp [hz, this]
  · rw [mul_comm]
    exact div_mul_cancel₀ child hz

theorem birth_or_update (a s a' s' : ℝ)
    (hs' : 0 ≤ s') (hl' : 0 ≤ a'-s')
    (h1 : s' ≤ s) (h2 : a'-s' ≤ a-s) :
    s*(s'/s) + (a-s)*((a'-s')/(a-s)) = a' := by
  rw [propagate s s' hs' h1, propagate (a-s) (a'-s') hl' h2]
  ring

noncomputable def pathWeight (w : ℕ → ℝ) : ℕ → ℝ
  | 0 => w 0
  | n+1 => pathWeight w n * (w (n+1) / w n)

/-- Following the conditional kernel recovers the stipulated unnormalized
    branch masses at every finite depth, including after extinction. -/
theorem pathWeight_eq (w : ℕ → ℝ) (hw : ∀ n, 0 ≤ w n)
    (hstep : ∀ n, w (n+1) ≤ w n) (n : ℕ) : pathWeight w n = w n := by
  induction n with
  | zero => rfl
  | succ k ih =>
    rw [pathWeight, ih]
    exact propagate _ _ (hw _) (hstep _)

end SequentialOverlap
#print axioms SequentialOverlap.capacity_feasible
#print axioms SequentialOverlap.capacity_children
#print axioms SequentialOverlap.patch_children
#print axioms SequentialOverlap.patch_dominated
#print axioms SequentialOverlap.allocation
#print axioms SequentialOverlap.propagate
#print axioms SequentialOverlap.birth_or_update
#print axioms SequentialOverlap.pathWeight_eq
