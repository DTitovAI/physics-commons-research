import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/- Supplementary algebra for the thermal current inequality. -/
namespace Chain

theorem link (u v x y : ℝ) (h : u = v) :
    (u*x-v*y)^2 = u^2*(x-y)^2 := by rw [h]; ring

theorem complete_square (a b z : ℝ) :
    (a+b)*(a*z^2+b*(1-z)^2)-a*b = ((a+b)*z-b)^2 := by ring

theorem cut_bound (a b z : ℝ) (ha : 0 < a) (hb : 0 < b) :
    (a+b)⁻¹*(a*b) ≤ a*z^2+b*(1-z)^2 := by
  rw [inv_mul_le_iff₀ (add_pos ha hb)]
  linarith only [complete_square a b z, sq_nonneg ((a+b)*z-b)]

theorem trial_cost (s L : ℝ) (hs : 0 < s) (hL : 0 < L) :
    s*(1+1/(2*(s/L)*L^2))+(s/L)/2/s = s+1/L := by
  field_simp
  ring

theorem cumulative_step (d x y r w : ℝ)
    (h : d*x ≤ y) (h' : d*w ≤ r) :
    d*(x+w) ≤ y+r := by linarith only [h,h']

theorem speed (b L V : ℝ) (hb : 0 < b) (hL : 0 < L) :
    b*(V^2*L/(b+L)) ≤ V^2*L := by
  rw [← mul_div_assoc, div_le_iff₀ (add_pos hb hL)]
  linarith only [mul_self_nonneg (V*L)]

theorem gap_from_prefix (s x M m u : ℝ) (h : m ≤ 1/(s*M)+s*x)
    (hs : 0 < s) (hM : 0 < M)
    (h₁ : s*x = u) (h₂ : s*M*u = 1) : m ≤ 2*u := by
  have h₃ : 1/(s*M) = u := by
    rw [div_eq_iff (mul_pos hs hM).ne']
    linarith only [h₂]
  linarith only [h,h₃,h₁]

theorem two_links (a m : ℝ) (ha : 0 < a) (hm : 0 < m) :
    1/(a^2*(1/(a^2*m))) = m := by field_simp

end Chain
