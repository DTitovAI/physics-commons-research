import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith

/- Partial result for PC-270.
The geometry supplies twelve orthogonal product vectors in the complement
of the leading three-plane. Their projection has diagonal weights p, q, z
in the remaining eigenspaces of lengths 12, 9, 1. We check the scalar
compression step and the last branch of the bound. The full APPT conjecture
and the construction of the projection are outside this file. -/

namespace ThreeLowerLevels
open Finset

theorem compression (a p : Fin 12 → ℝ) (b q : Fin 9 → ℝ) (μ z c : ℝ)
    (ha : ∀ i, c ≤ a i) (hp : ∀ i, p i ≤ 1)
    (hb : ∀ j, b j ≤ c) (hq : ∀ j, 0 ≤ q j)
    (hz : 0 ≤ z) (hm : -μ ≤ c)
    (hrank : (∑ i, p i) + (∑ j, q j) + z = 12)
    (htrace : 0 ≤ (∑ i, a i * p i) + (∑ j, b j * q j) - μ*z) :
    0 ≤ ∑ i, a i := by
  have h₁ : (∑ i, a i * p i) ≤ ∑ i, (a i + c * p i - c) := by
    apply sum_le_sum
    intro i _
    linarith [mul_nonneg (sub_nonneg.mpr (ha i)) (sub_nonneg.mpr (hp i))]
  have h₂ : (∑ j, b j * q j) ≤ ∑ j, c * q j := by
    apply sum_le_sum
    intro j _
    exact mul_le_mul_of_nonneg_right (hb j) (hq j)
  rw [sum_sub_distrib, sum_add_distrib, ← mul_sum] at h₁
  rw [← mul_sum] at h₂
  have e : (∑ _i : Fin 12, c) = 12*c := by simp
  rw [e] at h₁
  linarith [congrArg (fun t : ℝ => c*t) hrank, mul_le_mul_of_nonneg_right hm hz]

theorem tail (s μ E : ℝ) (a : Fin 12 → ℝ) (b : Fin 9 → ℝ)
    (ha : 0 ≤ ∑ i, a i)
    (htrace : s + (∑ i, a i) + (∑ j, b j) - μ = 1)
    (he : (∑ j, (b j)^2) ≤ E) :
    2 * (3/50) * (s-1-μ) - (3/50)^2 ≤ 9*E := by
  have ht : (∑ j, (-(2/150)*b j - (1/150:ℝ)^2)) ≤ ∑ j, (b j)^2 := by
    apply sum_le_sum
    intro j _
    linarith [sq_nonneg (b j + 1/150)]
  rw [sum_sub_distrib, ← mul_sum] at ht
  have e : (∑ _j : Fin 9, (1/150:ℝ)^2) = 9*(1/150:ℝ)^2 := by simp
  rw [e] at ht
  linarith

theorem oneColumn (s μ E r : ℝ)
    (hr : s^2 ≤ 3*r)
    (hb : (s^2-r)/2 ≤ (172322/100000)*(1-r-μ^2-E) + s*μ)
    (ht : 2*(3/50)*(s-1-μ)-(3/50)^2 ≤ 9*E) :
    s < 1502822/1000000 := by
  let u : ℝ := 1502822/1000000
  let m : ℝ := u/(2*(172322/100000))+(3/50)/9
  have h₁ := sq_nonneg (s-u)
  have h₂ := sq_nonneg (μ-m)
  have h₃ := sq_nonneg ((s-u)-(μ-m))
  dsimp [u,m] at h₁ h₂ h₃
  linarith

theorem endpoint (s r a g : ℝ) (hs : s^2 ≤ 3*r) (hu : r ≤ a^2)
    (hw : (s^2-r)/2 ≤ 3/2-a^2-3/2*g^2) : s ≤ 3/2 := by
  nlinarith [sq_nonneg g]

end ThreeLowerLevels
