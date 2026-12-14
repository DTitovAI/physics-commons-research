import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum

namespace Detector

-- Continuous quotient witness for each finite difference.
theorem factor (d : ℕ) :
    ∃ f : ℝ → ℝ, Continuous f ∧ ∀ x, 1-x^d = (1-x)*f x := by
  induction d with
  | zero =>
    refine ⟨fun _ => 0, continuous_const, ?_⟩
    intro x
    simp
  | succ n ih =>
    obtain ⟨f, hf, he⟩ := ih
    refine ⟨fun x => f x + x^n, hf.add (continuous_id.pow n), ?_⟩
    intro x
    dsimp only
    rw [mul_add, ← he x, pow_succ]
    ring

noncomputable def packet : ℕ → ℝ → ℝ
  | 0, _ => 1
  | n+1, x => packet n x * (1-x^(2^n))

theorem packet_order (n : ℕ) :
    ∃ f : ℝ → ℝ, Continuous f ∧ ∀ x, packet n x = (1-x)^n * f x := by
  induction n with
  | zero =>
    refine ⟨fun _ => 1, continuous_const, ?_⟩
    intro x
    simp [packet]
  | succ n ih =>
    obtain ⟨f, hf, he⟩ := ih
    obtain ⟨g, hg, h⟩ := factor (2^n)
    refine ⟨fun x => f x * g x, hf.mul hg, ?_⟩
    intro x
    dsimp only
    rw [packet, he, h, pow_succ]
    ring

theorem swapped_levels (F a b : ℝ) (C : ℝ → ℝ) (h : a+b = 0) :
    C (F+a) + C (F+b) = C (F-a) + C (F-b) := by
  have h₁ : F+a = F-b := by linarith
  have h₂ : F+b = F-a := by linarith
  rw [h₁,h₂,add_comm]

theorem trapped (a b v y : ℝ)
    (hv : a ≤ v) (hv' : v ≤ a + (b-a)/2 + (b-a)/64)
    (hy : (b-a)/16 < y) (hy' : y < (b-a)/8) :
    a < v + y ∧ v + y < b := by constructor <;> linarith

theorem rectangle_gap (a b v w y z : ℝ) (hab : a < b)
    (hv : v ≤ a+(b-a)/64) (hw : a+(b-a)/2-(b-a)/64 ≤ w)
    (hy : y-z ≤ (b-a)/16) : v+y < w+z := by linarith

theorem indistinguishable {X : Type} [MetricSpace X] (p u v : X) :
    dist u v / 2 ≤ max (dist p u) (dist p v) := by
  have H := dist_triangle u p v
  rw [dist_comm u p] at H
  linarith [le_max_left (dist p u) (dist p v), le_max_right (dist p u) (dist p v)]

end Detector
