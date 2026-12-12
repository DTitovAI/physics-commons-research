import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/- Local algebra in finite.md, transverse.md and two-waves.md.
   No assertion about existence of a common smooth start. -/
namespace ConditionalDispersion

theorem first_margin (e : ℝ) (he : e ≤ 3 / 4096) :
    (1-e)^2 / (4 * (1/2 - 1/128)) - 1 / 2 > 1 / 512 := by
  norm_num
  nlinarith [sq_nonneg e]

theorem late_margin (e : ℝ) (h0 : 0 ≤ e) (he : e ≤ 3 / 4096) :
    1 / 2 - (1+e)^2 / (4 * (1/2 + 1/256)) > 1 / 512 := by
  norm_num
  nlinarith [mul_nonneg h0 (sub_nonneg.mpr he)]

theorem modulation_test (p a : ℝ) (hp : 3 ≤ p) (hp' : p ≤ 22/7)
    (ha : 0 ≤ a) (ha' : a ≤ 1/64^8) :
    1 - p^2 / 16 + p^4 / 1024 + 64*a + 2*p*(4/128+100*a) < 3/4 := by
  have h : p^2 ≤ (22/7:ℝ)^2 := by nlinarith
  have h2 : p^4 ≤ (22/7:ℝ)^4 := by
    nlinarith [mul_nonneg (sq_nonneg p) (sub_nonneg.mpr h)]
  nlinarith [mul_nonneg ha (sub_nonneg.mpr hp')]

theorem no_unit_character (x y : ℝ) (h : x^2 + y^2 ≤ (3/4:ℝ)^2)
    (hcircle : x^2 + y^2 = 1) : False := by linarith

theorem weighted_quotient (a b e d : ℝ)
    (h : e*d ≤ -2*a^2 + 2*a*b) : e*d ≤ b^2/2 := by
  nlinarith [sq_nonneg (2*a-b)]

theorem slow_mode (x ell b : ℝ) (hell : 0 < ell) (h : 4 < ell*b) :
    (2/3)*x - ell*x^2/36 < b := by
  apply lt_of_mul_lt_mul_left _ (le_of_lt hell)
  nlinarith [sq_nonneg (ell*x-12)]

theorem two_mode_certificate (v0 v1 p0 p1 z b ell : ℝ)
    (h0 : v0 = b + ell*p0) (h1 : v1 = b + ell*p1) :
    z*v0 + (1-z)*v1 = b + ell*(z*p0+(1-z)*p1) := by
  rw [h0,h1]
  ring

theorem mirrored_gap (e f a b r : ℝ) (h : e ≤ r) (h' : f ≤ r)
    (ha : a-b ≤ e+f) : a-b ≤ 2*r := by linarith

end ConditionalDispersion
