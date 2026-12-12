import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination

/-!
Algebraic parts of the Gaussian flux estimates. No Euler weak-solution
or probability statements are assumed to have been formalized here.
-/

namespace GaussianFlux

noncomputable def cap (x y z : ℝ) := min x (y + z)
noncomputable def psi (x y z : ℝ) :=
  (x^2 - y^2) * cap x y z + (y^2 - z^2) * z

theorem spectral (x y z d e f : ℝ)
    (hz : 0 ≤ z) (hy : z ≤ y) (hx : y ≤ x)
    (hd : |d| ≤ x) (he : |e| ≤ y) (hf : |f| ≤ z)
    (tr : d + e + f = 0) :
    |x^2 * d + y^2 * e + z^2 * f| ≤ psi x y z := by
  have ha : |d| ≤ cap x y z := by
    refine le_min hd ?_
    rw [show d = -(e+f) by linarith, abs_neg]
    exact (abs_add_le e f).trans (add_le_add he hf)
  have p : 0 ≤ x^2 - y^2 := by nlinarith
  have q : 0 ≤ y^2 - z^2 := by nlinarith
  rw [show x^2 * d + y^2 * e + z^2 * f =
    (x^2 - y^2) * d - (y^2 - z^2) * f by linear_combination y^2 * tr]
  refine (abs_sub _ _).trans ?_
  rw [abs_mul, abs_of_nonneg p, abs_mul, abs_of_nonneg q]
  exact add_le_add (mul_le_mul_of_nonneg_left ha p)
    (mul_le_mul_of_nonneg_left hf q)

theorem attainable (x y z : ℝ) (hz : 0 ≤ z) (hy : z ≤ y) (hx : y ≤ x) :
    ∃ d e f : ℝ, |d| ≤ x ∧ |e| ≤ y ∧ |f| ≤ z ∧ d + e + f = 0 ∧
    x^2 * d + y^2 * e + z^2 * f = psi x y z := by
  have p : z ≤ cap x y z := le_min (by linarith) (by linarith)
  have q : cap x y z ≤ y + z := min_le_right _ _
  refine ⟨cap x y z, z - cap x y z, -z, ?_, ?_, ?_, ?_, ?_⟩
  · rw [abs_of_nonneg (show 0 ≤ cap x y z by linarith)]
    exact min_le_left _ _
  · rw [abs_le]
    constructor <;> linarith
  · rw [abs_neg, abs_of_nonneg hz]
  · ring
  · unfold psi
    ring

theorem deficit (x y z t : ℝ) (ht : t^2 = x^2 + y^2 + z^2) :
    4/9 * t^3 - psi x y z =
    3/4 * (y+z-2*t/3)^2 * (y+z+4*t/3) + 5/4*(y+z)*(y-z)^2 +
    (x^2-y^2)*(y+z-cap x y z) := by
  unfold psi
  linear_combination (y + z) * ht

theorem sharp_trace (x y z t : ℝ) (hz : 0 ≤ z) (hy : z ≤ y) (hx : y ≤ x)
    (ht0 : 0 ≤ t) (ht : t^2 = x^2 + y^2 + z^2) :
    psi x y z ≤ 4/9*t^3 := by
  have p : 0 ≤ x^2 - y^2 := by nlinarith
  have q : 0 ≤ y+z-cap x y z := sub_nonneg.mpr (min_le_right _ _)
  have h : 0 ≤ y := hz.trans hy
  rw [← sub_nonneg, deficit x y z t ht]
  positivity

/-- Majorize the two endpoints after varying the skew norm. -/
theorem strain_branch (a b c g : ℝ) (tr : a + b + c = 0)
    (ha : 0 ≤ a) (hg : g ≤ 4) :
    (4-g)*a*b*c + a*(1-(a^2+b^2+c^2)) ≤ a-(g+2)*a^3/4 := by
  have hn : 0 ≤ (6-g)*a*(b-c)^2 := by
    have h : 0 ≤ 6-g := by linarith
    positivity
  rw [show c = -a-b by linarith] at hn ⊢
  nlinarith only [hn]

theorem rotation_branch (a b s g : ℝ) (tr : a + b = s)
    (hs : 0 ≤ s) (hg : 2 ≤ g) :
    -(4-g)*a*b*s + g*s*(1-(a^2+b^2+s^2))/2 ≤
    g*s/2-(g+2)*s^3/2 := by
  have hn : 0 ≤ (g-2)*s*(a-b)^2 := by
    have h : 0 ≤ g-2 := by linarith
    positivity
  rw [show b = s-a by linarith] at hn ⊢
  nlinarith only [hn]

theorem cubic_peak (p q r v : ℝ) (hv : 0 ≤ v) (hr : 0 ≤ r)
    (hq : 0 ≤ q) (hp : p = 3*q*r^2) :
    p*v-q*v^3 ≤ 2*p*r/3 := by
  rw [hp]
  have h : 0 ≤ q*(v-r)^2*(v+2*r) := by positivity
  nlinarith only [h]

theorem balanced (g a s : ℝ) (hg : g^3 = 16) (hg0 : 0 ≤ g)
    (ha : 0 ≤ a) (hs : 0 ≤ s)
    (ha2 : 3*(g+2)*a^2 = 4) (hs2 : 3*(g+2)*s^2 = g) :
    2*a/3 = g*s/3 := by
  have h : 3*(g+2)*((2*a)^2-(g*s)^2) = 0 := by
    linear_combination 4 * ha2 - g^2 * hs2 - hg
  have hpos : 0 < 3*(g+2) := by positivity
  have he := (mul_eq_zero.mp h).resolve_left (ne_of_gt hpos)
  have hn : 0 ≤ g*s := by positivity
  nlinarith

/-- Combine the two endpoint bounds and interpolate in squared spin.
    The input inequality is (8) in the written proof. -/
theorem corrected (a b c g u v r f : ℝ)
    (tr : a+b+c = 0) (ha : 0 ≤ a) (hc : c ≤ 0)
    (hg : 2 ≤ g) (hg' : g ≤ 4) (hg3 : g^3 = 16)
    (hu : 0 ≤ u) (hv : 0 ≤ v)
    (hu2 : 3*(g+2)*u^2 = 4) (hv2 : 3*(g+2)*v^2 = g)
    (hr : 0 ≤ r) (hr' : 2*r ≤ 1-(a^2+b^2+c^2))
    (hf : f ≤ (4-g)*a*b*c+a*(1-(a^2+b^2+c^2)-2*r)+g*(-c)*r) :
    f ≤ 2*u/3 := by
  have hg0 : 0 ≤ g := by linarith
  have hs : 0 ≤ -c := by linarith
  by_cases h : g*(-c)-2*a ≤ 0
  · have mono := mul_nonpos_of_nonpos_of_nonneg h hr
    have bd := strain_branch a b c g tr ha hg'
    have pk := cubic_peak 1 ((g+2)/4) u a ha hu (by positivity) (by linarith)
    linarith only [hf, mono, bd, pk]
  · have mono := mul_nonneg (le_of_not_ge h) (sub_nonneg.mpr hr')
    have bd := rotation_branch a b (-c) g (by linarith) hs hg
    have pk := cubic_peak (g/2) ((g+2)/2) v (-c) hs hv (by positivity) (by linarith)
    have eq := balanced g u v hg3 hg0 hu hv hu2 hv2
    linarith only [hf, mono, bd, pk, eq]

end GaussianFlux

#print axioms GaussianFlux.spectral
#print axioms GaussianFlux.attainable
#print axioms GaussianFlux.deficit
#print axioms GaussianFlux.sharp_trace
#print axioms GaussianFlux.strain_branch
#print axioms GaussianFlux.rotation_branch
#print axioms GaussianFlux.cubic_peak
#print axioms GaussianFlux.balanced
#print axioms GaussianFlux.corrected
