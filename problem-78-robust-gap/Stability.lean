import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Analysis.Complex.Basic

/- Auxiliary scalar and cycle lemmas. The support and classification steps remain written. -/
namespace SparseStability

theorem twoLargeImpossible (m b c t : ℕ) (hlow : m < 2*t)
    (hp : b+c ≤ m) (hb : t ≤ b) (hc : t ≤ c) : False := by omega

theorem lowCell (remaining covered error : ℝ)
    (rest : remaining ≤ error + covered) :
    covered + remaining ≤ error + 2*covered := by linarith

theorem projectionStep (c k budget child : ℝ)
    (hk : 0 ≤ k) (hc : child ≤ c * budget) :
    budget + 2*k*child ≤ (1+2*k*c) * budget := by
  have h := mul_le_mul_of_nonneg_left hc (show 0 ≤ 2*k by positivity)
  linarith

theorem globalBudget (d e₀ e₁ e₂ r : ℝ)
    (hd : d ≤ 1 / (10:ℝ)^25)
    (h₀ : e₀ ≤ (2+543*3000000)*d)
    (h₁ : e₁ ≤ (1+6*1863)*e₀)
    (h₂ : e₂ ≤ (1+2*1863)*e₁)
    (hr : r ≤ (1+29809)*e₂) :
    e₂ < 1/(10:ℝ)^8 ∧ r < 1/4000 ∧ (r+d)/1024 < 1/4000000 := by
  norm_num at *
  constructor
  · linarith
  constructor <;> linarith

theorem oddBound (z : ℕ → ℂ) (n : ℕ) (q : ℝ)
    (h : ∀ i < n, ‖z i + z (i+1)‖ ≤ q) :
    ‖z n - (-1:ℂ)^n * z 0‖ ≤ (n:ℝ)*q := by
  induction n with
  | zero => simp
  | succ n ih =>
    have t := ih (fun i hi => h i (by omega))
    have hh := h n (by omega)
    have u := norm_sub_le (z n + z (n+1)) (z n - (-1:ℂ)^n * z 0)
    rw [show z (n+1) - (-1:ℂ)^(n+1) * z 0 =
        z n + z (n+1) - (z n - (-1:ℂ)^n * z 0) by ring]
    push_cast
    linarith

theorem noOddCycle (z : ℕ → ℂ) (n : ℕ) (hn : n ≤ 7)
    (parity : Odd n) (hc : z n = z 0) (unit : ‖z 0‖ = 1)
    (h : ∀ i < n, ‖z i + z (i+1)‖ ≤ 1/10) : False := by
  have u := oddBound z n (1/10) h
  rw [hc, parity.neg_one_pow, neg_one_mul, sub_neg_eq_add, ← two_smul ℂ, norm_smul, unit] at u
  have bound : (n:ℝ) ≤ 7 := by exact_mod_cast hn
  norm_num at u
  linarith
end SparseStability
