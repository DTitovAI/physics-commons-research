import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- The scalar part of the two-edge bound. The Maxwell hypotheses are proved
in the accompanying written argument. -/
namespace MaxwellOverlap

theorem overlap_forces_one_loss {nl nu a b c : ℝ}
    (hl : 0 < nl) (hu : 0 < nu) (h : c ≤ nu * a + nl * b) :
    c / (2 * nu + nl) ≤ max (a / 2) b := by
  apply (div_le_iff₀ (by linarith : 0 < 2 * nu + nl)).2
  have h₁ := mul_le_mul_of_nonneg_left
    (le_max_left (a / 2) b) (le_of_lt hu)
  have h₂ := mul_le_mul_of_nonneg_left
    (le_max_right (a / 2) b) (le_of_lt hl)
  linarith

theorem product_estimate {K x y e : ℝ} (hK : 1 ≤ K) (hx : 0 ≤ x)
    (hy : 0 ≤ y) (hx1 : x ≤ 1) (hy1 : y ≤ 1) (he : e ≤ max x y) :
    (K - (K-1)*x) * (1 - ((K-1)/K)*y) ≤ K - (K-1)*e := by
  have hk0 : 0 < K := by linarith
  have hdiff : 0 ≤ K-1 := by linarith
  have hratio : 0 ≤ (K-1)/K := div_nonneg hdiff hk0.le
  have hratio1 : (K-1)/K ≤ 1 := (div_le_iff₀ hk0).2 (by linarith)
  have hleft : 0 ≤ K-(K-1)*x := by nlinarith [mul_nonneg hdiff (sub_nonneg.mpr hx1)]
  have hright : 0 ≤ 1-((K-1)/K)*y := by
    nlinarith [mul_nonneg hratio (sub_nonneg.mpr hy1)]
  have idK : (K-1)/K * K = K-1 := div_mul_cancel₀ _ hk0.ne'
  rcases le_max_iff.mp he with hex | hey
  · calc
      _ ≤ (K-(K-1)*x)*1 := mul_le_mul_of_nonneg_left
        (by nlinarith [mul_nonneg hratio hy]) hleft
      _ ≤ _ := by nlinarith [mul_nonneg hdiff (sub_nonneg.mpr hex)]
  · calc
      _ ≤ K * (1-((K-1)/K)*y) := mul_le_mul_of_nonneg_right
        (by nlinarith [mul_nonneg hdiff hx]) hright
      _ = K - ((K-1)/K * K)*y := by ring
      _ ≤ _ := by rw [idK]; nlinarith [mul_nonneg hdiff (sub_nonneg.mpr hey)]

theorem strict_index_bound {B K e : ℝ} (hB : 1 < B)
    (he : 0 < e) (he1 : e < 1) (h : B^2 ≤ K-(K-1)*e) :
    B < Real.sqrt ((B^2-e)/(1-e)) ∧ Real.sqrt ((B^2-e)/(1-e)) ≤ Real.sqrt K := by
  have hd : 0 < 1-e := by linarith
  have hB2 : 1 < B^2 := by nlinarith
  have hs : B^2 < (B^2-e)/(1-e) := (lt_div_iff₀ hd).2 (by
    nlinarith [mul_pos he (sub_pos.mpr hB2)])
  have hp : 0 ≤ (B^2-e)/(1-e) := le_trans (sq_nonneg B) hs.le
  have ht := Real.sq_sqrt hp
  constructor
  · nlinarith [Real.sqrt_nonneg ((B^2-e)/(1-e))]
  · apply Real.sqrt_le_sqrt
    apply (div_le_iff₀ hd).2
    nlinarith

end MaxwellOverlap
