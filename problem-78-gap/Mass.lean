import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Analysis.Real.Pi.Bounds

/- Arithmetic and finite-sum lemmas for the support argument. -/
namespace Ququart

theorem fourEntries (h c d : ℝ) (cap : h ≤ 7/5)
    (q : h+c=2) (r : h+d=2) (s : c+d=1) : False := by
  linarith

theorem smallPair (e mass count : ℕ) (low : e ≤ 3)
    (n : 8 ≤ count) (defn : count = e + mass)
    (triCap : mass ≤ 10) (dichotomy : mass ≤ 4 ∨ 12 ≤ mass) : False := by
  omega

theorem rareSymbol (e k : ℕ) (bound : e < 12)
    (loads : 4*k ≤ e) (volume : 8 ≤ 4*k) : k = 2 := by omega

theorem fewLarge (x y z : ℕ) (hz : 8 ≤ z) (total : x+y+z < 32) : x < 12 ∨ y < 12 := by omega

theorem slice {p q : ℕ} (hp : 2 ≤ p) (hq : 2 ≤ q)
    (sum : p+q=4) : p = 2 ∧ q = 2 := by omega

theorem boxContradiction {ι : Type} [Fintype ι] (w : ι → ℝ) (A B C D : ι → Prop)
    [DecidablePred A] [DecidablePred B] [DecidablePred C] [DecidablePred D]
    (positive : ∀ i, 0 ≤ w i)
    (inside : ∀ i, A i ∨ B i ∨ C i → D i)
    (ma : ∑ i, (if A i then w i else 0) = 8)
    (mb : ∑ i, (if B i then w i else 0) = 8)
    (mc : ∑ i, (if C i then w i else 0) = 8)
    (mab : ∑ i, (if A i ∧ B i then w i else 0) = 4)
    (mac : ∑ i, (if A i ∧ C i then w i else 0) = 4)
    (mbc : ∑ i, (if B i ∧ C i then w i else 0) = 4)
    (mabc : ∑ i, (if A i ∧ B i ∧ C i then w i else 0) = 2)
    (cap : ∑ i, (if D i then w i else 0) ≤ 64/5) : False := by
  have h : ∑ i, ((if A i then w i else 0) + (if B i then w i else 0)
      + (if C i then w i else 0) - (if A i ∧ B i then w i else 0)
      - (if A i ∧ C i then w i else 0) - (if B i ∧ C i then w i else 0)
      + (if A i ∧ B i ∧ C i then w i else 0)) ≤ ∑ i, (if D i then w i else 0) := by
    apply Finset.sum_le_sum
    intro i _
    have hi := inside i
    have hp := positive i
    by_cases a : A i <;> by_cases b : B i <;> by_cases c : C i <;>
      by_cases d : D i <;> simp [a,b,c,d] at hi ⊢
    all_goals linarith
  simp only [Finset.sum_add_distrib, Finset.sum_sub_distrib] at h
  linarith

#print axioms boxContradiction
end Ququart
