import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/- Scalar estimates. No assertion about formalizing the matrix statements. -/
namespace SignQutrits

theorem negative_mass (y u z : ℝ)
    (h : y^2 + (1+y)^2/2 ≤ 1 - 2*z^2) (hu : u = y+z) :
    (3*u+1)^2 ≤ 7 := by
  rw [hu]
  nlinarith [sq_nonneg (3*y+1-4*z)]

theorem residual (di dj qi qj b : ℝ)
    (hi : 1 ≤ di) (hj : 1 ≤ dj)
    (hqi : di-1/2 ≤ qi) (hqj : dj-1/2 ≤ qj)
    (hb : b^2 ≤ (di-1)*(dj-1)) :
    b^2 ≤ qi*qj := by
  have h₁ : 0 ≤ qi := by linarith
  have h₂ : 0 ≤ dj-1 := by linarith
  have h₃ : di-1 ≤ qi := by linarith
  have h₄ : dj-1 ≤ qj := by linarith
  exact le_trans hb (le_trans (mul_le_mul_of_nonneg_right h₃ h₂)
    (mul_le_mul_of_nonneg_left h₄ h₁))

theorem charge (v p a : ℝ) (hp : p ≤ 1/2) (ha : 1 + v^2/2 ≤ a) :
    (2*v+p+(v+p))/3 ≤ a := by
  nlinarith [sq_nonneg (v-1)]

theorem other_charge (v p e : ℝ) (hp : p ≤ 1/2) (hv : v ≤ e)
    (he : e^2 = 1/2) : (2*v+p+e)/3 ≤ 1 := by
  have h : e ≤ 3/4 := by nlinarith [sq_nonneg (e-3/4)]
  linarith

theorem path_bound (t : ℝ) (lo : 1 ≤ t) (hi : t ≤ 1280777/1000000) :
    8*(47*t)^2 < 9*(57:ℝ)^2 := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hi) (show 0 ≤ 1280777/1000000+t by linarith)]

theorem coordinate (r : ℝ) (h : (332/1000)^2 * (1-r) ≤ (8/9)*r) :
    1/10 < r := by linarith

theorem alignment (s : ℝ) (hs : s^2 = 30) :
    2*s ≤ (10 * (332/1000:ℝ))^2 := by
  nlinarith [sq_nonneg (s-11/2)]

theorem perturbation (a : ℝ) (ha : 0 ≤ a) (h : a ≤ 1/100000) :
    4*a + (37/10)*(20*a+100*a^2) ≤ (7/20)*(3/1250) := by
  nlinarith [mul_nonneg ha (sub_nonneg.mpr h)]

theorem ratio (r : ℝ) (hr : 0 ≤ r) (eq : r^2=2) :
    7/3 < (1+r)*(967/1000) := by
  have lb : 1414/1000 < r := by
    by_contra! e
    nlinarith [mul_nonneg hr (sub_nonneg.mpr e)]
  linarith

theorem spectrum : 8*(35:ℝ)^2 < 9*(33:ℝ)^2 := by norm_num

end SignQutrits
