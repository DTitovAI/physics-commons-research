import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum

/- Algebra for the two-mode bound and tracking. No formalization of the
PDE, the Hilbert space inversion or the infinite lattice estimate. -/
namespace PairedCut
open Finset

/-- Two lattice points with the same detuning in the same horizontal
row coincide if the horizontal shift is nonzero. Exchange x and y otherwise. -/
theorem detuningRow (x x' y h k : ℤ) (hn : h ≠ 0)
    (heq : ((x+h)^2 + (y+k)^2) - (x^2+y^2) =
      ((x'+h)^2 + (y+k)^2) - (x'^2+y^2)) : x=x' := by
  have hp : h * (x-x') = 0 := by linarith
  exact sub_eq_zero.mp ((mul_eq_zero.mp hp).resolve_left hn)

theorem detuningBound (a b d : ℝ) (ha : 1/2 ≤ a) (hb : 1/2 ≤ b)
    (hd : 0 ≤ d) (ht : d ≤ a+b) :
    1 / (a*b) ≤ 2 / (1+d) * (1/a + 1/b) := by
  have h1 : 0 < a := by linarith
  have h2 : 0 < b := by linarith
  have h3 : 0 < 1+d := by linarith
  field_simp
  linarith

/-- Bound the cut sum including the case of equal squared radii. -/
theorem pairSum {ι : Type} (s : Finset ι) (a b : ι → ℝ) (d : ℝ)
    (ha : ∀ i ∈ s, 1/2 ≤ a i) (hb : ∀ i ∈ s, 1/2 ≤ b i)
    (hd : 0 ≤ d) (ht : ∀ i ∈ s, d ≤ a i + b i) :
    (∑ i ∈ s, 1 / (a i*b i)) ≤
      2 / (1+d) * ((∑ i ∈ s, 1/a i) + ∑ i ∈ s, 1/b i) := by
  rw [← sum_add_distrib, Finset.mul_sum]
  exact sum_le_sum (fun i hi => detuningBound _ _ _ (ha i hi) (hb i hi) hd (ht i hi))

/-- A finite collection of shifts has a common cut if the weighted sum
of their separate means is small. -/
theorem commonCut {ι κ : Type} (s : Finset ι) (h : Finset κ)
    (hs : s.Nonempty) (w : κ → ℝ) (f : ι → κ → ℝ) (B : ℝ)
    (hb : (∑ j ∈ h, w j * ∑ i ∈ s, f i j) ≤ ↑s.card * B) :
    ∃ i ∈ s, (∑ j ∈ h, w j * f i j) ≤ B := by
  by_contra! no
  have hlt : (∑ _i ∈ s, B) < ∑ i ∈ s, ∑ j ∈ h, w j * f i j :=
    sum_lt_sum_of_nonempty hs no
  rw [sum_const, nsmul_eq_mul, sum_comm] at hlt
  simp_rw [← Finset.mul_sum] at hlt
  exact not_lt_of_ge hb hlt

theorem pairedSquare (m dj dn C a : ℝ) (hj : 0 < dj)
    (hm : m^2 ≤ C^2 * (dj * dn)) :
    (m*a)^2 / dj ≤ C^2 * (dn * a^2) := by
  apply (div_le_iff₀ hj).mpr
  linarith only [mul_le_mul_of_nonneg_right hm (sq_nonneg a)]

theorem traceConstant (z p q c L : ℝ) (hq : 0 ≤ q) (hs : q < 1)
    (hc : 0 < c) (hc2 : c^2=2)
    (h : z ≤ p/c + q*z) (hl : L ≤ q*z/c) :
    L ≤ q * p / (2*(1-q)) := by
  have hz : c*(1-q)*z ≤ p := by
    have hh := (le_div_iff₀ hc).mp (show z-q*z ≤ p/c by linarith)
    linarith
  have ht := (le_div_iff₀ hc).mp hl
  apply (le_div_iff₀ (show 0 < 2*(1-q) by linarith)).mpr
  have aux := mul_le_mul_of_nonneg_right ht (show 0 ≤ c*(1-q) by
    exact mul_nonneg hc.le (sub_nonneg.mpr hs.le))
  have hfinal : L*c^2*(1-q) ≤ q*p := by
    linarith only [aux, mul_le_mul_of_nonneg_left hz hq]
  rw [hc2] at hfinal
  linarith

theorem witness : (1:ℝ)<5/4 ∧ (5:ℝ)/4<4/3 ∧ (4:ℝ)/3 ≤ 17/12 ∧
    (9:ℝ)/4+1/8 < 2*(5/4) := by norm_num
end PairedCut
