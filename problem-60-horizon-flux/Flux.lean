import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Analysis.Real.Pi.Bounds

namespace StaticFlux

open Real

-- Endpoint cancellation in the traced optical index form, f = 1/V.
theorem indexEnd (V f n H : ℝ) (inv : f*V=1) :
    -2*f^2*n-f^2*(V*H-2*n) = -f*H := by
  calc
    _ = -(f*V)*(f*H) := by ring
    _ = _ := by rw [inv]; ring

-- A tangent block with diagonal x,y, off-diagonal d, mixed entries b,c.
theorem bochnerSplit (x y d b c n : ℝ) :
    (x^2+y^2+2*d^2+2*b^2+2*c^2+n^2)-(b^2+c^2+n^2) =
    (x+y)^2/2 + ((x-y)^2/2+2*d^2) + b^2+c^2 := by ring

theorem fluxDerivative (q s g y h : ℝ) (gauss : y=2*π*q-h/4+s/2) :
    (h/2+s+g)-2*(4*π-y) = 2*s+g+4*π*(q-2) := by
  rw [gauss]
  ring

theorem outerGate (y d : ℝ) (hd : d ≤ 4*π) (gate : y=4*π-d/2) :
    2*π ≤ y := by linarith

theorem lowLapse (q s g y h : ℝ) (gauss : y=2*π*q-h/4+s/2)
    (hy : 2*π ≤ y) (hh : 0 ≤ h) (hg : 0 ≤ g) (hs : 0 ≤ s)
    (heuler : q ≤ 0 ∨ 2 ≤ q) :
    0 ≤ 2*s+g+4*π*(q-2) := by
  rcases heuler with hq|hq
  · have hn : π*q ≤ 0 := mul_nonpos_of_nonneg_of_nonpos pi_pos.le hq
    linarith
  · have hn := mul_nonneg pi_pos.le (sub_nonneg.mpr hq)
    linarith

theorem horizonVariance (a b j : ℝ) (mean : a*b=4*π) :
    j+6*(4*π)+9*a = (j-2*b*(4*π)+b^2*a)+a*(b+3)^2 := by
  rw [← mean]
  ring

theorem radiusGap (r b k : ℝ) (h : r^2*b=1) (hk : 2*r*k=1+3*r^2) :
    4*π*r^2*(b+3)^2=16*π*k^2 := by
  have h1 : r*(b+3) = 2*k := by
    have hr : r ≠ 0 := by intro h0; rw [h0] at h; norm_num at h
    apply mul_left_cancel₀ hr
    linarith
  calc
    _ = 4*π*(r*(b+3))^2 := by ring
    _ = _ := by rw [h1]; ring

theorem bound (k k0 var bulk low top : ℝ) (hl : 0 ≤ low) (ht : 0 ≤ top)
    (bal : 16*π*(k^2-k0^2) = var+4*k^2*(low+bulk+top)) :
    var+4*k^2*bulk ≤ 16*π*(k^2-k0^2) := by
  rw [bal]
  linarith [mul_nonneg (sq_nonneg k) (add_nonneg hl ht)]

theorem massConservation (r dr ddr : ℝ)
    (curv : 2*r*ddr=1+3*r^2-dr^2) :
    dr*(1+r^2-dr^2)+r*(2*r*dr-2*dr*ddr)=0 := by
  calc
    _ = dr*(1+3*r^2-dr^2-2*r*ddr) := by ring
    _ = 0 := by rw [curv]; ring

#print axioms indexEnd
#print axioms bochnerSplit
#print axioms fluxDerivative
#print axioms lowLapse
#print axioms radiusGap
#print axioms bound
#print axioms massConservation
end StaticFlux
