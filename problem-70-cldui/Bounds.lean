import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

/- Scalar bounds in the constructive CLDUI separability proof. -/
namespace Problem70

def overlap (a L t v : ℝ) : ℝ := 2*a*L*v + L^2*(t-(t-v)^2)

/-- Apply the row second-moment bounds outside the two selected columns.
    In the matrix argument they follow from H^2 ≤ H. -/
theorem row_moments {ι : Type*} (K : Finset ι) (x y : ι → ℝ)
    {a L h k v : ℝ}
    (hx : ∑ j ∈ K, (x j)^2 ≤ h-h^2-v^2)
    (hy : ∑ j ∈ K, (y j)^2 ≤ k-k^2-v^2) :
    2*a*L*v + L^2*((h+k)*v+∑ j ∈ K, x j*y j)
      ≤ overlap a L ((h+k)/2) v := by
  have hterm : (∑ j ∈ K, 2*(x j*y j)) ≤
      ∑ j ∈ K, ((x j)^2 + (y j)^2) :=
    Finset.sum_le_sum fun j _ => by nlinarith only [sq_nonneg (x j-y j)]
  rw [← Finset.mul_sum, Finset.sum_add_distrib] at hterm
  have hsum : (h+k)*v+(∑ j ∈ K, x j*y j)
      ≤ (h+k)/2-((h+k)/2-v)^2 := by
    nlinarith only [hterm, hx, hy, sq_nonneg (h-k)]
  unfold overlap
  linarith only [mul_le_mul_of_nonneg_left hsum (sq_nonneg L)]

private theorem monotone_overlap {a L t v w : ℝ}
    (ha : 0 ≤ a) (hL : 0 ≤ L) (hvw : v ≤ w) (hwt : w ≤ t) :
    overlap a L t v ≤ overlap a L t w := by
  have hn : 0 ≤ 2*t-v-w := by linarith
  have h := mul_nonneg (sub_nonneg.mpr hvw)
    (add_nonneg (by positivity : 0 ≤ 2*a*L) (mul_nonneg (sq_nonneg L) hn))
  unfold overlap
  nlinarith only [h]

private theorem lower_half {a L t v : ℝ} (ha : 0 ≤ a) (hL : 0 ≤ L)
    (hvt : v ≤ t) (ht : t ≤ 1/2) : overlap a L t v ≤ a*L+L^2/2 := by
  calc
    overlap a L t v ≤ overlap a L t t :=
      monotone_overlap ha hL hvt (le_refl _)
    _ ≤ a*L+L^2/2 := by
      have h := mul_nonneg (sub_nonneg.mpr ht)
        (add_nonneg (by positivity : 0 ≤ 2*a*L) (sq_nonneg L))
      unfold overlap
      nlinarith only [h]

theorem row_near_scalar {a L t v : ℝ} (ha : 0 ≤ a) (hL : 0 ≤ L)
    (hspread : L ≤ 2*a) (hv : v ≤ t) (hv' : v ≤ 1-t) :
    overlap a L t v ≤ a*L+L^2/2 := by
  by_cases ht : t ≤ 1/2
  · exact lower_half ha hL hv ht
  · have hu : 0 ≤ t-1/2 := by linarith
    have h := monotone_overlap ha hL hv' (show 1-t ≤ t by linarith)
    have h₁ := mul_nonneg (mul_nonneg hL (sub_nonneg.mpr hspread)) hu
    have h₂ := mul_nonneg (sq_nonneg L) (sq_nonneg (t-1/2))
    unfold overlap at *
    nlinarith only [h, h₁, h₂]

theorem row_shifted {L t v : ℝ} (hL : 0 ≤ L) (hv : v ≤ t) (hv' : v ≤ 1-t) :
    overlap 0 L t v ≤ 9*L^2/16 := by
  by_cases ht : t ≤ 1/2
  · have h := lower_half (show (0:ℝ) ≤ 0 by rfl) hL hv ht
    nlinarith only [h, sq_nonneg L]
  · have h := monotone_overlap (show (0:ℝ) ≤ 0 by rfl) hL hv'
      (show 1-t ≤ t by linarith)
    have h₂ := mul_nonneg (sq_nonneg L) (sq_nonneg (t-5/8))
    unfold overlap at *
    nlinarith only [h, h₂]

/-- Normalize by the smallest directed population p. Then a = √(s/p),
    r = (q/p)^(1/4), and top = M/p. The two budget hypotheses follow
    from the four-slot test using a third directed population. -/
theorem far_spectrum {a r top : ℝ} (ha : 0 ≤ a) (hr : 1 ≤ r)
    (hpops : r^4 ≤ 1+2*a*r^2) (htop : top ≤ 1+2*a*r^2)
    (hfar : 9*a^2 < top) : 4*(top-a^2) ≤ 7*r^2 := by
  have hr0 : 0 ≤ r := by linarith
  have hsmall : 3*a^2 < 1 := by
    by_contra! hn
    have hrq : r^2 ≤ 3*a := by
      by_contra! hbad
      have hprod := mul_pos (sub_pos.mpr hbad)
        (show 0 < r^2+a by nlinarith only [hbad, ha])
      nlinarith only [hprod, hpops, hn]
    have hprod := mul_nonneg ha (sub_nonneg.mpr hrq)
    nlinarith only [hprod, htop, hfar, hn]
  have hthree : a ≤ 3/4 := by
    by_contra! hbad
    have hprod := mul_pos (sub_pos.mpr hbad)
      (show 0 < a+3/4 by linarith)
    nlinarith only [hsmall, hprod]
  have hr2 : r ≤ 2 := by
    by_contra! hbad
    have hs : 4 < r^2 := by
      nlinarith only [mul_pos (sub_pos.mpr hbad) (show 0 < r+2 by linarith)]
    have hp₁ := mul_nonneg (sq_nonneg r) (sub_nonneg.mpr hthree)
    have hp₂ := mul_nonneg (sq_nonneg r) (sub_nonneg.mpr hs.le)
    nlinarith only [hpops, hp₁, hp₂, hs]
  have hx : 0 ≤ r+1-2*r*a := by
    nlinarith only [mul_nonneg hr0 (sub_nonneg.mpr hthree), hr2]
  have hbetter : top ≤ r^2+2*a*r := by
    nlinarith only [htop, mul_nonneg (sub_nonneg.mpr hr) hx]
  have hratio : 2*a ≤ r := by
    by_contra! hbad
    have h₁ := mul_nonneg (sub_nonneg.mpr hbad.le) (show 0 ≤ 2*a+r by linarith)
    have h₂ := mul_nonneg ha (sub_nonneg.mpr hbad.le)
    nlinarith only [h₁, h₂, hbetter, hfar, sq_nonneg a]
  have hprod := mul_nonneg (sub_nonneg.mpr hratio)
    (show 0 ≤ 3*r-2*a by linarith)
  nlinarith only [hprod, hbetter]

#print axioms row_moments
#print axioms row_near_scalar
#print axioms row_shifted
#print axioms far_spectrum

end Problem70
