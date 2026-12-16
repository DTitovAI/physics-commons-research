import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

namespace Chain

-- If a term touches both r-th cells, at least 2r-1 insertions are needed.
theorem short_side (a b k r : ℕ) (hk : k+1 < 2*r) (h : a+b ≤ k+1) :
    a < r ∨ b < r := by omega

-- First affordable bond, with no restriction on histories to its right.
theorem first (cost : ℕ → ℕ) (m b : ℕ) (h : ∃ i < b, cost i ≤ m) :
    ∃ i < b, cost i ≤ m ∧ ∀ j < i, m < cost j := by
  classical
  have f := Nat.find_spec h
  refine ⟨Nat.find h, f.1, f.2, ?_⟩
  intro j hj
  by_contra! hj'
  exact Nat.find_min h hj ⟨lt_trans hj f.1, hj'⟩

theorem triple_separation (i j : ℕ) (hi : i < j) (h : i % 3 = j % 3) :
    i+1 < j-1 := by omega

-- A Gaussian tail suffices even after the base-interval cost.
theorem pay (c m v : ℝ) (hc : 0 ≤ c) (hm : 4 ≤ m) (hv : v ≤ c*m/4) :
    m*v-c*(m-2)*m ≤ -c*m^2/4 := by
  have hm' : 0 ≤ m := by linarith
  have h1 := mul_le_mul_of_nonneg_left hv hm'
  have h2 := mul_nonneg (mul_nonneg hc hm') (show 0 ≤ m-4 by linarith)
  linarith

-- Coefficient in the k-th short-time rank band and square completion.
theorem exponent (k h x : ℝ) :
    h*k-2*x*(2*k+1) = -2*x+(h-4*x)*k := by ring

theorem gaussian (k a d : ℝ) :
    2*a*(d*k-a*k^2) ≤ d^2 - a^2*k^2 := by
  nlinarith [sq_nonneg (d-a*k)]

-- Interpolating q+1 low-rank matrices leaves a missing direction.
theorem rank_budget (q N : ℕ) (hn : 1 ≤ N) :
    (q+1)*((N-1)/(q+1)) < N := by
  have h := Nat.div_mul_le_self (N-1) (q+1)
  rw [Nat.mul_comm]
  omega

theorem interpolation_contradiction (err eps W s : ℝ)
    (hs : 0 < s) (h0 : (1+W)*eps ≤ s/4) (h1 : W*err ≤ s/4)
    (h2 : s ≤ eps + W*(eps + err)) : False := by linarith

end Chain
#print axioms Chain.first
#print axioms Chain.pay
#print axioms Chain.rank_budget
#print axioms Chain.interpolation_contradiction
