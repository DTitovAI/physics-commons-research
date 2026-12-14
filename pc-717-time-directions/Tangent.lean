import Mathlib.Analysis.Real.Pi.Bounds
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

/-!
Auxiliary scalar estimates. In the doubling step f n is the normalized
increment at scale 2^n and r = 2^(-2/3). The PDE and tangent limits are
in the written proof.
-/
noncomputable section
namespace TangentAudit

theorem twoBases (a b c e : ℝ) (ha : |a-c| ≤ e) (hb : |b-c| ≤ e) :
    |a-b| ≤ 2*e := by
  rw [abs_le] at ha hb ⊢
  constructor <;> linarith

theorem recurrence (x y e q : ℝ) (h : |q*y-2*x| ≤ 2*e) :
    x ≤ e + (q/2)*y := by
  rw [abs_le] at h
  linarith

theorem doubling (f : ℕ → ℝ) (M r e : ℝ)
    (hr : 0 ≤ r) (hr' : r < 1)
    (hb : ∀ n, f n ≤ M) (h : ∀ n, f n ≤ e + r*f (n+1)) :
    f 0 ≤ e/(1-r) := by
  have hbd : BddAbove (Set.range f) := by
    refine ⟨M, ?_⟩
    rintro _ ⟨n, rfl⟩
    exact hb n
  have hs : (⨆ n, f n) ≤ e + r*(⨆ n, f n) := by
    apply ciSup_le
    intro n
    exact (h n).trans (add_le_add le_rfl
      (mul_le_mul_of_nonneg_left (le_ciSup hbd (n+1)) hr))
  apply (le_ciSup hbd 0).trans
  apply (le_div_iff₀ (by linarith : 0 < 1-r)).mpr
  linarith

theorem columns (s₁ s₂ s₃ M e : ℝ)
    (h₁ : |s₁| ≤ M^2*e) (h₂ : |s₂| ≤ M^2*e) (h₃ : |s₃| ≤ (M*e)*M) :
    |s₁+s₂+s₃| ≤ 3*M^2*e := by
  rw [abs_le] at h₁ h₂ h₃ ⊢
  constructor <;> linarith

theorem nonzeroFlux (y z : ℝ) (hy : 0 < y) (hz : 0 ≤ z) (hu : z < 1) :
    0 < (y^2-(y*z)^2)/4 := by
  have ht : 0 < y^2*(1-z)*(1+z) :=
    mul_pos (mul_pos (by positivity) (by linarith)) (by positivity)
  linarith

theorem angleMajorant (v : ℝ) (n : ℕ) (_hv : 0 ≤ v) (hu : v ≤ 1) :
    (if v = 0 then (1:ℝ) else 0) ≤ (1-v)^n := by
  split
  · next h => simp [h]
  · exact pow_nonneg (by linarith) _

theorem momentDecreases (v : ℝ) (n : ℕ) (hv : 0 ≤ v) (hu : v ≤ 1) :
    (1-v)^(n+1) ≤ (1-v)^n := by
  rw [pow_succ]
  exact mul_le_of_le_one_right (pow_nonneg (by linarith) n) (by linarith)

#print axioms twoBases
#print axioms recurrence
#print axioms doubling
#print axioms columns
#print axioms nonzeroFlux
#print axioms angleMajorant
#print axioms momentDecreases
end TangentAudit
