import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

open Finset

namespace LocalCounts

theorem square_flux (a b u v : ℝ) :
    (a-u)*b + u*(b-v) = a*b-u*v := by ring

theorem cascade (m : ℝ) (u : ℕ → ℝ) (n : ℕ) :
    ∑ i ∈ range n, m*(u i-u (i+1)) = m*(u 0-u n) := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [sum_range_succ, ih]
    ring

theorem curl_div (x y z s : ℤ) :
    ((x-y)-(z-s))+(-(x-z) - (-(y-s))) = 0 := by ring

theorem interval_counts (a b c d : ℤ) (i j : ℤ) :
    (512*(i+1)+a-(512*i+b)) + (512*(j+1)+c-(512*j+d)) =
      1024+(a-b)+(c-d) := by ring

theorem slot_budget (u v : ℤ) (hl : -103 ≤ u) (hh : u ≤ 103)
    (vl : -103 ≤ v) (vh : v ≤ 103) :
    0 < 512+u ∧ 0 < 512+v ∧ 1024+u+v ≤ 1600 := by
  exact ⟨by linarith, by linarith, by linarith⟩

theorem hidden_count (a b prediction : ℝ) :
    |a-b| ≤ |a-prediction| + |b-prediction| := by
  have h := abs_add_le (a-prediction) (prediction-b)
  rw [abs_sub_comm prediction b] at h
  rw [show a-prediction+(prediction-b) = a-b by ring] at h
  exact h

end LocalCounts
