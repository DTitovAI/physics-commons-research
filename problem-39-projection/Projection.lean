import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Analysis.Real.Pi.Bounds

/- Auxiliary checks for the projection and dual estimates. -/
namespace CouetteTrial

theorem tailSurplus (D K B t Q s G : ℝ)
    (d : 0 < D) (dk : D ≤ K) (b : 0 ≤ B) (t0 : 0 < t)
    (g : K*B < G) (budget : t^2*G ≤ D*Q-D*s) :
    t^2*B < Q-s := by
  have g' : D*B < G := lt_of_le_of_lt (mul_le_mul_of_nonneg_right dk b) g
  apply lt_of_mul_lt_mul_left _ d.le
  have ht := mul_lt_mul_of_pos_left g' (show 0 < t^2 by positivity)
  linarith

theorem forceBudget (z c H p q s B t : ℝ)
    (hs : p ≤ q) (hh : 0 ≤ H)
    (hmargin : t*z ≤ c*(q^2-s-t^2*B)) :
    t*z+t^2*B*c+p*H+c*s ≤ q*H+c*q^2 := by
  linarith [mul_le_mul_of_nonneg_right hs hh]

theorem zeroStationary (k Q af ath : ℝ)
    (budget : af = -k*Q) (cancel : ath = -af) :
    k*Q-ath = 0 := by linarith

theorem highSquare (b z c : ℝ) (hb : 0 < b) :
    2*c*z-b*z^2 ≤ c^2/b := by
  apply (le_div_iff₀ hb).mpr
  linarith [sq_nonneg (b*z-c)]

theorem noCommonBudget (G B k a b n m : ℝ)
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hB : 0 ≤ B)
    (hn : n ≤ B) (hm : m ≤ B) (hk : a+b ≤ k)
    (hg : G ≤ a*n + b*m) : ¬ k*B < G := by
  have u := mul_le_mul_of_nonneg_left hn ha
  have v := mul_le_mul_of_nonneg_left hm hb
  have w := mul_le_mul_of_nonneg_right hk hB
  linarith

theorem tailConstants :
    3*(23:ℝ)*(1/63)*(1/(63*61)) +
    (755749/1000000)*((1/63)^2+23^2*(1/(63*61))^2) <
    100/50088-1/1000 := by norm_num

theorem numericalGap :
    (755737:ℝ)/1000000 * (161952/1000000) + (278/100000000) <
    1223959030/10000000000 := by norm_num

#print axioms tailSurplus
#print axioms forceBudget
#print axioms zeroStationary
#print axioms highSquare
#print axioms noCommonBudget
#print axioms tailConstants
#print axioms numericalGap
end CouetteTrial
