import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum

/- Scalar parts of the entropy, variance, obstruction and transfer estimates.
   No stochastic calculus, quantum dynamics or entropy inequalities are assumed formalized. -/
open Real Set
namespace RecordEstimate

theorem secant (x : ℝ) (hx : 1 ≤ x) :
    2*x*log x ≤ x*x-1 := by
  let f := fun z : ℝ => z*z - 1 - 2*z*log z
  have p : ∀ z ∈ Icc 1 x, 0 < z := fun z hz => lt_of_lt_of_le zero_lt_one hz.1
  have cf : ContinuousOn f (Icc 1 x) :=
    ((continuousOn_id.mul continuousOn_id).sub continuousOn_const).sub
      ((continuousOn_const.mul continuousOn_id).mul
        (continuousOn_id.log (fun z hz => (p z hz).ne')))
  have mf : MonotoneOn f (Icc 1 x) := by
    apply monotoneOn_of_hasDerivWithinAt_nonneg
       (f' := fun z => (1*z+z*1) - (2*log z+2*z*(1/z))) (convex_Icc 1 x) cf
    · intro z hz
      rw [interior_Icc] at hz
      have hp := p z (Ioo_subset_Icc_self hz)
      have hi : HasDerivAt (fun w : ℝ => w) 1 z := hasDerivAt_id' z
      have ht : HasDerivAt (fun w : ℝ => 2*w) 2 z := by simpa using hi.const_mul 2
      exact (((hi.mul hi).sub_const 1).sub
          (ht.mul (hi.log hp.ne'))).hasDerivWithinAt
    · intro z hz
      rw [interior_Icc] at hz
      have hp := p z (Ioo_subset_Icc_self hz)
      have he : 2*z*(1/z) = 2 := by field_simp
      linarith [log_le_sub_one_of_pos hp]
  have hs := mf (left_mem_Icc.mpr hx) (right_mem_Icc.mpr hx) hx
  dsimp [f] at hs
  rw [log_one] at hs
  linarith

theorem divided (a b : ℝ) (hb : 0 < b) (hab : b < a) :
    4*a*b*((log a-log b)/(a-b)) ≤ 2*(a+b) := by
  have ha := lt_trans hb hab
  have he := secant (a/b) ((one_le_div hb).mpr hab.le)
  rw [log_div ha.ne' hb.ne'] at he
  field_simp at he
  rw [← mul_div_assoc]
  apply (div_le_iff₀ (sub_pos.mpr hab)).mpr
  linarith only [he]

theorem informationCost (v : ℝ) : 2*v-4*v^2 ≤ 1/4 := by
  nlinarith [sq_nonneg (2*v-1/2)]

theorem drift (D v z c h a k s M rate L₀ : ℝ)
    (hD : 0 ≤ D) (hv : 0 ≤ v) (hM : 0 ≤ M)
    (hl : rate ≤ k-c) (hk : rate ≤ 2*k)
    (hd : h ≤ -k*D + c*(D+1) + 2*s^2*M*z + 2*s^2*M*L₀)
    (ha : a ≤ -2*k*v + 6*k + 4*s^2*M - 4*s^2*M*z^2) :
    h+a ≤ -rate*(D+v) + c + 6*k + (17/4+2*L₀)*M*s^2 := by
  linarith only [hd, ha, mul_le_mul_of_nonneg_right hl hD,
    mul_le_mul_of_nonneg_right hk hv,
    mul_le_mul_of_nonneg_left (informationCost z) (show 0 ≤ M*s^2 by positivity)]

theorem productObstruction (x y joint d : ℝ) (hx : |x| ≤ d) (hy : |y| ≤ 1)
    (he : |joint-x*y| ≤ d) : joint ≤ 2*d := by
  have hh : |x*y| ≤ d := by
    rw [abs_mul]
    exact (mul_le_mul_of_nonneg_left hy (abs_nonneg x)).trans (by simpa)
  linarith [le_abs_self (joint-x*y),le_abs_self (x*y)]

theorem regret (f g F G ε Δ : ℝ) (hf : |F-f| ≤ Δ) (hg : |G-g| ≤ Δ)
    (h : f ≤ g+ε) : F ≤ G+ε+2*Δ := by
  linarith [le_abs_self (F-f),neg_le_abs (G-g)]

theorem fluctuation (m d q : ℝ) (he : q^2 = m*(d+1)) (hm : 0 ≤ m)
    (hd : 0 ≤ d) : 3*2*4*q*48*q+12*m ≤ 1200*m*(d+1) := by
  nlinarith [mul_nonneg hm hd]
end RecordEstimate
