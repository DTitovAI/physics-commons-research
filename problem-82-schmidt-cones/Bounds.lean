import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Analysis.Real.Pi.Bounds

/- Scalar estimates for the two orientation construction in proof.md. -/
namespace ErasureBudget

theorem top_up (l : ℝ) (hl : 94/100 ≤ l) : l/2+46/100 ≤ l := by linarith

theorem layer (t : ℝ) (ht : 2 ≤ t) :
    3/2 + 4*t/9 + (t^2+2)/648 + 106/100 + 46/100
    ≤ (999/1000)*(1+t^2) := by
  nlinarith [sq_nonneg (t-2)]

theorem misses (t : ℝ) (ht : 2 ≤ t) :
    238/100 ≤ (999/2000)*(1+t^2) := by
  nlinarith [sq_nonneg (t-2)]

theorem both (m u g : ℝ) :
    (u-g)/2+(u-g)/2+(m-u)=m-g := by ring

theorem leftover (m u : ℝ) :
    u/2 + u + (3/2)*(m-u) = (3/2)*m := by ring

theorem large (n d q : ℝ) (hq : 0 < q)
    (h1 : n*d^2 ≤ q/36) (h2 : d^2 ≤ q^2/36) :
    q^2+6*n*q*d^2+4*d^2 ≤ (5/4+1/36)*q^2 := by
  nlinarith [mul_le_mul_of_nonneg_right h1 hq.le]

theorem angular (d t : ℝ) :
    (3/2 + (11/7+2)*d*t + 3/2*(d*t)^2)
      - (1 - 2*d*t + (d*t)^2 - d^2) ≤ (1/2 + 50/3*d^2)*(1+t^2) := by
  nlinarith [sq_nonneg (t-(39/7)*d), sq_nonneg d, sq_nonneg (d*t)]

theorem threshold_gap (q eta : ℝ) :
    eta * (3 + q) - 2*(1 + q) = (3*eta - 2) - (2-eta)*q := by ring

end ErasureBudget
