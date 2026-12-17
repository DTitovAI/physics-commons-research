import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace EntropySeries

-- Finite-dimensional algebra used for the retained lists.
theorem anchor_bound (a b r t q u : ℝ) (hr : 0 < r)
    (hstep : a + r * q ≤ b) (htail : b ≤ a + 16 * t)
    (hscale : 16 * t ≤ r * u) : q ≤ u := by
  apply le_of_mul_le_mul_left _ hr
  linarith

-- The curvature cost in the supporting inequality.
theorem tangent (a b c k : ℝ) (h : a ≤ b)
    (ident : b = a + c - k) : k ≤ c := by linarith

theorem unique_contact (cost value gap mu : ℝ)
    (hmu : 0 < mu) (hg : 0 ≤ gap)
    (hp : mu * gap ≤ cost - value) (he : cost = value) :
    gap = 0 := by
  have h : gap ≤ 0 := by
    apply le_of_mul_le_mul_left _ hmu
    rw [mul_zero]
    linarith
  exact le_antisymm h hg

theorem split_at_contact (x y : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y)
    (h : x + y = 0) : x = 0 ∧ y = 0 := by
  constructor <;> linarith

-- The inequality on all other coordinates after pricing.
theorem third_band (z t : ℝ) (h : (1:ℝ)/144 ≤ z + t)
    (ht : t ≤ (1:ℝ)/512) : (1:ℝ)/288 ≤ z := by linarith

theorem second_band (z t : ℝ) (h : 8 ≤ 576*z + t) (ht : t ≤ 4) :
    (1:ℝ)/144 ≤ z := by linarith

theorem tilt_control (z u v : ℝ) (hz : 0 ≤ z) (hu : 0 ≤ u)
    (hv : v = z / 128 + u / 128) (hz' : z ≤ 8) (hu' : u ≤ 8) :
    3/4 ≤ 1 - 2*v ∧ 1 - 2*v ≤ 1 := by
  constructor <;> linarith
-- An exposed contact test implies extremality against arbitrary summands.
def ev (h c : Fin 15 → ℝ) : ℝ :=
  ∑ i, c i * h i

def Multiple (c b : Fin 15 → ℝ) : Prop :=
  ∃ s : ℝ, 0 ≤ s ∧ ∀ i, b i = s * c i

theorem exposed_extreme (valid : (Fin 15 → ℝ) → Prop)
    (h c : Fin 15 → ℝ)
    (dual : ∀ b, valid b → 0 ≤ ev h b)
    (contact : ev h c = 0)
    (uniqueRay : ∀ b, valid b → ev h b = 0 → Multiple c b)
    (a b : Fin 15 → ℝ) (ha : valid a) (hb : valid b)
    (hs : ∀ i, c i = a i + b i) :
    Multiple c a ∧ Multiple c b := by
  have add : ev h c = ev h a + ev h b := by
    unfold ev
    rw [← Finset.sum_add_distrib]
    apply Finset.sum_congr rfl
    intro i _
    rw [hs i, add_mul]
  have hz : ev h a + ev h b = 0 := add.symm.trans contact
  obtain ⟨h1, h2⟩ := split_at_contact _ _ (dual a ha) (dual b hb) hz
  exact ⟨uniqueRay a ha h1, uniqueRay b hb h2⟩

end EntropySeries
