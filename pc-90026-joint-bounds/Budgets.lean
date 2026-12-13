import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/- Order conditions and transition identities are derived in the paper.
   These lemmas only verify selected consequences for real scalars. -/
namespace JointBudget

theorem fourEqual
    (u : ℝ) (target : u = 1/6)
    (low : u ≥ (544/1000) * (1/2 - 3/(1971/500)^2)) : False := by
  linarith

theorem outputMoment (t X : ℝ) (t0 : 0 ≤ t)
    (ht : (X-t/2)^2 ≤ t*(1971/500-t)/12) :
    X ≤ (2*t+1)/3 := by
  by_contra! h
  have sq : ((t+2)/6)^2 < (X-t/2)^2 := by
    apply pow_lt_pow_left₀ (by linarith) (by linarith) (by decide)
  nlinarith [sq_nonneg (1-t)]

theorem bigDiagonal (d t : ℝ) (h : 2/3 < d)
    (t1 : t ≤ 1) (tlo : 1 ≤ (2*(500/1971)+d)*t)
    (tpos : 0 < t)
    (budget : 1 ≥ 1/3 + ((1971/500)/2-1)*d + (500/1971+2/3-d)*t) :
    87/10 < d := by
  by_cases e : d ≤ 500/1971+2/3
  · have ht : 1/2 ≤ t := by
      nlinarith [mul_le_mul_of_nonneg_right e tpos.le]
    nlinarith [mul_le_mul_of_nonneg_left ht (sub_nonneg.mpr e)]
  · have ex : 500/1971+2/3-d ≤ 0 := by linarith
    nlinarith [mul_nonpos_of_nonpos_of_nonneg ex (sub_nonneg.mpr t1)]

theorem minNode (d h x : ℝ)
    (hd : 87/10 < d) (hlo : d ≤ h) (hhi : h ≤ d+500/1971)
    (hx : 0 < x) (upper : x ≤ 2/3)
    (matrix : (3*d-1)*x*(h-x) ≤
       ((3*h-2)*(500/1971)+(3*d-1)*x-(2*d-h))*(d+500/1971-x)) :
    False := by
  let q : ℝ := 500/1971
  let k : ℝ := d+q
  have rearr : (2*d-h-(3*h-2)*q)*(k-x) ≤ (3*d-1)*x*(k-h) := by
    unfold k q
    linarith only [matrix]
  have e : (1-3*q)*k ≤ 2*d-h-(3*h-2)*q := by unfold k q; linarith
  have f : (3*d-1)*(k-h) ≤ 3*q*k := by
    unfold k q
    nlinarith [mul_le_mul_of_nonneg_left hlo (show 0 ≤ 3*d-1 by linarith)]
  have g := mul_le_mul_of_nonneg_right e (show 0 ≤ k-x by unfold k q; linarith)
  have j := mul_le_mul_of_nonneg_right f hx.le
  have bad : (1-3*q)*k ≤ x := by
    apply le_of_mul_le_mul_left _ (show 0 < k by unfold k q; linarith)
    linarith only [rearr,g,j]
  unfold k q at bad
  linarith

theorem cubicBudget :
    let R : ℝ := 237/50
    let a : ℝ := 493/1000
    let b : ℝ := 9515/10000
    let g : ℝ → ℝ := fun x => x^3/3-(a+b)*x^2/2+a*b*x
    R*(1/12-(a+b)/6+a*b/2) >
      g (4296/10000)+2*g a+max (g (947/1000)) (g (956/1000))+1/100000 := by
  dsimp
  rw [max_def]
  split <;> norm_num

theorem fiveFinal (H : ℝ) (hi : H ≤ 956/1000) :
    H/6-1/8+1/100000 < (4296/10000)*
      (H/2-1/3-4*H/(237/50)^2+1/(2*(237/50))) := by
  ring_nf
  linarith

end JointBudget
