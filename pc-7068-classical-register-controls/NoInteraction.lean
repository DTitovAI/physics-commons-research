import Mathlib.Algebra.Group.Subgroup.Basic
import Mathlib.GroupTheory.Subgroup.Simple
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith

namespace RegisterControls

/-- The two-label simple-group dichotomy underlying the classification. -/
theorem two_labels {H : Type*} [Group H] [IsSimpleGroup H]
    (K : Subgroup (H × H)) (diagonal : ∀ h : H, (h,h) ∈ K) :
    (∀ a b : H, (a,b) ∈ K → a = b) ∨ K = ⊤ := by
  let N : Subgroup H :=
    { carrier := {h | ((1:H),h) ∈ K}
      one_mem' := K.one_mem
      mul_mem' := fun ha hb => by simpa [Prod.mul_def] using K.mul_mem ha hb
      inv_mem' := fun ha => by simpa using K.inv_mem ha }
  have memN (h : H) : h ∈ N ↔ ((1:H),h) ∈ K := Iff.rfl
  let normalKernel : N.Normal := ⟨fun a ha g => by
    apply (memN _).mpr
    simpa [Prod.mul_def] using
      K.mul_mem (K.mul_mem (diagonal g) ((memN a).mp ha)) (K.inv_mem (diagonal g))⟩
  rcases IsSimpleGroup.eq_bot_or_eq_top_of_normal N with hk | hk
  · left
    intro a b hab
    have hmem : b / a ∈ N := by
      apply (memN _).mpr
      simpa [Prod.div_def] using K.div_mem hab (diagonal a)
    rw [hk, Subgroup.mem_bot, div_eq_one] at hmem
    exact hmem.symm
  · right
    apply top_unique
    rintro ⟨a,b⟩ _
    have hmem : b / a ∈ N := by simp [hk]
    have hpair := K.mul_mem ((memN _).mp hmem) (diagonal a)
    simpa [Prod.mul_def] using hpair

/-- Alternation and vanishing of the cyclic commutator imply the adjoint identity. -/
theorem cyclic_adjoint {ι : Type*} (m : (ι → ℝ) → (ι → ℝ) → (ι → ℝ))
    (alt : ∀ a b, m a b = -m b a) (negR : ∀ a b, m a (-b) = -m a b)
    (cycle : ∀ x y z i, (m x (m y z) i - m y (m x z) i) +
      (m y (m z x) i - m z (m y x) i) + (m z (m x y) i - m x (m z y) i) = 0)
    (x y z : ι → ℝ) (i : ι) :
    m x (m y z) i - m y (m x z) i = m (m x y) z i := by
  have fact (a b c : ι → ℝ) : m a (m b c) i = -m a (m c b) i := by
    rw [alt b c,negR]
    rfl
  have outer := congrFun (alt (m x y) z) i
  change m (m x y) z i = -m z (m x y) i at outer
  linarith [cycle x y z i, fact y x z, fact z y x, fact x z y]

theorem dimension_obstruction (q : ℝ) (hq : 0 < q) (bound : q * (q-1) ≤ 2*q) :
    q ≤ 3 := by
  by_contra! bad
  nlinarith [mul_pos hq (sub_pos.mpr bad)]

end RegisterControls
