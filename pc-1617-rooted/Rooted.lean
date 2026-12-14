import Mathlib.Analysis.Real.Pi.Bounds
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-!
Finite component charging identities and real inequalities for the local
bracket. The continuum geometry and the probability estimates are separate.
-/
noncomputable section
namespace Rooted
open Finset

variable {α β : Type*} [DecidableEq β]

def size (s : Finset α) (label : α → β) (b : β) : ℝ :=
  ((s.filter (fun x => label x = b)).card : ℝ)

theorem countByRoot (s : Finset α) (label : α → β) :
    (∑ x ∈ s, 1 / size s label (label x)) = ((s.image label).card : ℝ) := by
  have hu : ∀ i ∈ s, label i ∈ s.image label :=
    fun _ hi => mem_image_of_mem _ hi
  rw [← sum_fiberwise_of_maps_to' hu (fun b => 1 / size s label b)]
  calc
    _ = ∑ _b ∈ s.image label, (1 : ℝ) := by
      refine sum_congr rfl ?_
      intro b hb
      obtain ⟨x, hx, hxb⟩ := mem_image.mp hb
      have hc := Finset.card_pos.mpr (show (s.filter (fun x => label x = b)).Nonempty
        from ⟨x, mem_filter.mpr ⟨hx, hxb⟩⟩)
      have h : size s label b ≠ 0 := by
        unfold size
        exact_mod_cast hc.ne'
      rw [sum_const, nsmul_eq_mul]
      change size s label b * (1 / size s label b) = 1
      field_simp
    _ = _ := by simp

theorem escapeCharge (s : Finset α) (patch : α → β) (w : α → ℝ)
    (h : ∀ x ∈ s, w x ≤ 1 / size s patch (patch x)) :
    (∑ x ∈ s, w x) ≤ ((s.image patch).card : ℝ) := by
  exact (sum_le_sum h).trans_eq (countByRoot s patch)

theorem capUpper (v V M : ℝ) (hv : 0 < v) (h : v ≤ V) (hM : 1/V ≤ M) :
    1/V ≤ min M (1/v) := by
  exact le_min hM (one_div_le_one_div_of_le hv h)

theorem inverseLipschitz (x y a : ℝ) (ha : 0 < a) (hx : a ≤ x) (hy : x ≤ y) :
    1/x - 1/y ≤ (y-x)/a^2 := by
  have u : 0 < x := ha.trans_le hx
  have v : 0 < y := u.trans_le hy
  have h : 0 ≤ (y-x)*(x*y-a^2) := by
    apply mul_nonneg (sub_nonneg.mpr hy)
    rw [sq]
    exact sub_nonneg.mpr (mul_le_mul hx (hx.trans hy) ha.le u.le)
  field_simp
  linarith

theorem narrowBracket (w base lo hi e : ℝ)
    (h₁ : lo-e ≤ w) (h₂ : w ≤ hi+e) (h₃ : lo ≤ base) (h₄ : base ≤ hi) :
    |w-base| ≤ hi-lo+e := by
  rw [abs_le]
  constructor <;> linarith

theorem normalizedEscape (mass volume area r C : ℝ) (hv : 0 < volume) (hr : 0 < r)
    (h : mass * volume ≤ area) (h' : area * r ≤ C * volume) :
    mass ≤ C/r := by
  apply (le_div_iff₀ hr).mpr
  apply le_of_mul_le_mul_right _ hv
  linarith [mul_le_mul_of_nonneg_right h hr.le]

#print axioms countByRoot
#print axioms escapeCharge
#print axioms capUpper
#print axioms inverseLipschitz
#print axioms narrowBracket
#print axioms normalizedEscape
end Rooted
