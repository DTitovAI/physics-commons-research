import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/- Scalar reductions only, with the notation of the argument in proof.md. -/
namespace Chain

theorem pressure_to_measurement (F M a D₁ D₂ e : ℝ)
    (hv : a - D₁ ≤ F) (hd : D₂ ≤ a - M) (he : D₁ = D₂ + e) :
    M ≤ F + e := by linarith

theorem quadratic_tilt (K N t p l : ℝ)
    (h : p ≤ l + K*N*t^2) (he : l = -2*K*N*t^2) :
    p ≤ -K*N*t^2 := by linarith

theorem covariance_strip (p d : ℝ) (hp : 1 ≤ p) (hd : d ≤ 1/8) :
    p/2 + 1/4 ≤ p-d := by linarith

theorem clip_transfer (M P u : ℝ) (hu : 0 < u)
    (h : u * P ≤ M) (h2 : M ≤ u^2) :
    P ≤ u := by
  apply le_of_mul_le_mul_left _ hu
  linarith

theorem scale_induction (a C u v b k : ℝ)
    (ha : 0 ≤ a) (hu : u ≤ C*v) (hv : 0 ≤ v)
    (hb : a*C+b ≤ C*k) : a*u+b*v ≤ C*(k*v) := by
  linarith only [mul_le_mul_of_nonneg_left hu ha, mul_le_mul_of_nonneg_right hb hv]

theorem macroscopic_margin (alpha : ℝ) (h : 2 < alpha) :
    0 < (alpha+2)/2-2 ∧ (alpha+2)/2-2 = (alpha-2)/2 := by
  constructor <;> linarith

theorem symmetric_cost (s t : ℝ) :
    s*t ≤ (s^2+t^2)/2 := by linarith only [sq_nonneg (s-t)]

end Chain
