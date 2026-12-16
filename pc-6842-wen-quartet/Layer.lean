import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace Layer
variable {R : Type} [Ring R]

theorem localized (c h : R) :
    2*(c*h*c) = c*c*h+h*c*c-(c*(c*h-h*c)-(c*h-h*c)*c) := by
  noncomm_ring

theorem oneBracket (p c h : R) (hp : p*h*p=0) (hc : p*c=c*p) :
    p*(c*h-h*c)*p=0 := by
  have hl : p*(c*h)*p=c*(p*h*p) := by
    rw [← mul_assoc p c, hc]; noncomm_ring
  have hr : p*(h*c)*p=(p*h*p)*c := by
    rw [mul_assoc p (h*c), mul_assoc h c, ← hc]; noncomm_ring
  rw [mul_sub, sub_mul, hl, hr, hp, mul_zero, zero_mul, sub_zero]

theorem noVacuumBlock (p c h : R) (hp : p*h*p=0) (hc : p*c=c*p) :
    p*(c*(c*h-h*c)-(c*h-h*c)*c)*p=0 :=
  oneBracket p c _ (oneBracket p c h hp hc) hc

theorem sparse (D x c a : ℝ) (hc : 0 ≤ c) (ha : 0 ≤ a)
    (h : D ≤ 2*x+c) (hx : x^2 ≤ a*D) : D ≤ 4*a+2*c := by
  by_contra! hbad
  have hd : 0 < D := by linarith
  have h1 : (D-c)^2 ≤ (2*x)^2 := by
    nlinarith [mul_nonneg (show 0 ≤ 2*x-(D-c) by linarith)
      (show 0 ≤ 2*x+(D-c) by linarith)]
  nlinarith [mul_pos hd (sub_pos.mpr hbad), sq_nonneg c]

theorem weight (w w' a L : ℝ) (h : 5*w ≤ L) (h' : 5*w' ≤ L)
    (ha : 2*a < L) (hL : 0 < L) : w+w'+a < L := by
  linarith

theorem absorb (m e r C : ℝ) (h : m ≤ e+r+C) (hr : r ≤ m/2) :
    m ≤ 2*(e+C) := by linarith
end Layer
#print axioms Layer.localized
#print axioms Layer.noVacuumBlock
#print axioms Layer.sparse
#print axioms Layer.weight
#print axioms Layer.absorb
