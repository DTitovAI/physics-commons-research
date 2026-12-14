import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity

/- Finite balance, polarization and necessary-condition algebra only. -/
namespace StratifiedBudget

theorem balance (k p inj dk dp transferK transferP exchange : ℝ)
    (hk : k = inj - dk - transferK + exchange)
    (hp : p = -dp - transferP - exchange)
    (hs : k+p=0) :
    transferK + transferP = inj - (dk+dp) := by linarith

theorem oscillator (a t c s d w A C : ℝ)
    (ha : a= -d*c+w*s+A) (ht : t= -d*s-w*c+C) :
    a*s + c*t = w*(s^2-c^2) - 2*d*c*s + A*s + c*C := by
  rw [ha,ht]
  ring

theorem dissipativeCross (x y : ℝ) :
    |2*x*y| ≤ x^2 + y^2 := by
  rw [abs_le]
  constructor
  · nlinarith [sq_nonneg (x+y)]
  · nlinarith [sq_nonneg (x-y)]

theorem forcing (d r s k g : ℝ) (hr : k^2*s^2 < r) (hg : 0 < g)
    (h : d*r ≤ d*k^2*s^2 + k*s^3/g) :
    d ≤ k*s^3/(g*(r-k^2*s^2)) := by
  have hp : 0 < r-k^2*s^2 := sub_pos.mpr hr
  apply (le_div_iff₀ (mul_pos hg hp)).mpr
  have h1 : d*r-d*k^2*s^2 ≤ k*s^3/g := by linarith
  have h2 := (le_div_iff₀ hg).mp h1
  linarith

theorem boxIdentity (a b c d : ℝ) :
    (c+d)+(b+d)=(a+b+c+d)+d-a := by ring

theorem alternative (j elem pulse axis : ℝ) (bound : j ≤ elem+pulse+axis)
    (he : elem < j/2) : j/4 ≤ pulse ∨ j/4 ≤ axis := by
  by_contra! h
  linarith

#print axioms balance
#print axioms oscillator
#print axioms dissipativeCross
#print axioms forcing
#print axioms boxIdentity
#print axioms alternative
end StratifiedBudget
