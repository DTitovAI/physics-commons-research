import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Analysis.Real.Pi.Bounds

/- Finite algebra and ordering for the written argument. No PDE formalization. -/
namespace FluxBands

theorem cap_in_band (t y : ℝ) (ht : 0 < t) (hy : t ≤ y) (hb : y ≤ 2*t) :
    0 ≤ 2*t*y - (y-t)^2 ∧ 2*t*y - (y-t)^2 ≤ 3*t^2 := by
  constructor
  · nlinarith [mul_nonneg (sub_nonneg.mpr hb) (sub_nonneg.mpr hy)]
  · nlinarith [sq_nonneg (2*t-y)]

theorem localize (d total inside error term : ℝ)
    (h : 3*d/4 ≤ total) (hi : inside ≤ d/4)
    (hE : error ≤ d/4) (hc : total-inside ≤ term + error) :
    d/4 ≤ term := by linarith

theorem cost (d t b u : ℝ) (hd : 0 < d) (ht : 0 < t)
    (hu : d/4 ≤ u) (hb : u^2*t ≤ d*b) :
    d*t/16 ≤ b := by
  have h : (d/4)^2 ≤ u^2 := by nlinarith
  have hr := mul_le_mul_of_nonneg_right h ht.le
  apply le_of_mul_le_mul_left _ hd
  linarith

theorem projection (d t b z v : ℝ) (hv : 0 < v)
    (h : d*t/16 ≤ b) (hz : b ≤ v^2*z) :
    d*t/16 / v^2 ≤ z := by
  apply (div_le_iff₀ (by positivity : (0:ℝ) < v^2)).mpr
  nlinarith

theorem normalized (d t b c a : ℝ) (hc : 0 < c) (ha : 0 < a)
    (ht : 4*c*a*t = d) (h : d*t/16 ≤ b) :
    d^2 / (64*c*a) ≤ b := by
  apply (div_le_iff₀ (by positivity : (0:ℝ) < 64*c*a)).mpr
  have h1 := mul_le_mul_of_nonneg_right h (by positivity : (0:ℝ) ≤ 64*c*a)
  have h2 := congrArg (fun x : ℝ => d*x) ht
  linarith

theorem separate (a b s t d : ℝ) (ha : 0 < a) (ht : 0 < t)
    (hb : 2*a ≤ b) (hx : a*s = d) (hy : b*t = d) :
    2*t ≤ s := by
  apply le_of_mul_le_mul_left _ ha
  linarith [mul_le_mul_of_nonneg_right hb ht.le]

theorem disjoint (s t y : ℝ) (h : 2*t ≤ s) (hs : s < y) (ht : y < 2*t) :
    False := by linarith

theorem budget {ι : Type} (I : Finset ι) (z v : ι → ℝ) (c d : ℝ)
    (hc : 0 < c) (hs : ∀ i ∈ I, c * v i ≤ z i) (hz : ∑ i ∈ I, z i ≤ d) :
    ∑ i ∈ I, v i ≤ d / c := by
  apply (le_div_iff₀ hc).mpr
  rw [mul_comm, Finset.mul_sum]
  exact (Finset.sum_le_sum hs).trans hz

theorem shell_exponent (a g : ℝ) (h : 2 ≤ a + 2*g) :
    (2/3 - a) + 2*(2/3 - g) ≤ 0 := by linarith

end FluxBands
