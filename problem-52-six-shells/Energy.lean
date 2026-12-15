import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Analysis.SpecialFunctions.Log.Basic

namespace Shells

-- Remainder after projecting onto an entire hydrogenic ground space.
theorem quadratic (Z u v a p g : ℝ) (hz : 10000000000000 ≤ Z)
    (hu : 0 ≤ u) (hv : 0 ≤ v) (hn : u^2+v^2=1)
    (ha : a ≤ 6550) (hp : p ≤ 6600) (hg : 15/6272 ≤ g) :
    Z*p - 21500000000 ≤ Z*p*u^2 + Z^2*g*v^2 - 2*Z*a*u*v := by
  have hz' : 0 ≤ Z := by linarith
  have ha' := mul_le_mul_of_nonneg_left ha (show 0 ≤ 2*Z*u*v by positivity)
  have eh : Z*p ≤ Z^2*g - Z^2/500 := by
    have hl : p ≤ Z * (g-1/500) := by
      have l : 6600 ≤ Z * (15/6272-1/500) := by linarith
      exact hp.trans (l.trans (mul_le_mul_of_nonneg_left (by linarith) hz'))
    nlinarith [mul_le_mul_of_nonneg_left hl hz']
  have hu' : u^2 ≤ 1 := by nlinarith
  have b : u ≤ 1 := by nlinarith
  have e2 := mul_le_mul_of_nonneg_right eh (sq_nonneg v)
  have p0 := congrArg (fun x : ℝ => Z*p*x) hn
  have t := mul_le_mul_of_nonneg_left b (show 0 ≤ 13100*Z*v by positivity)
  nlinarith [sq_nonneg (Z*v-3275000)]

theorem interior (x y z Z : ℝ) (hz : 10000000000000 ≤ Z)
    (h : 1/200 ≤ x+z-2*y) :
    0 < (Z*x-21500000000) + (Z*z-21500000000) - 2*Z*y := by
  have hz' : 0 ≤ Z := by linarith
  nlinarith [mul_le_mul_of_nonneg_left h hz']

theorem closure (Z g p : ℝ) (hz : 10000000000000 ≤ Z)
    (hg : 15/6272 ≤ g) (hp : p ≤ 6600) : 0 < Z^2*g-2*Z*p := by
  have hz' : 0 < Z := by linarith
  have ha : 0 < Z*g-2*p := by
    nlinarith [mul_le_mul_of_nonneg_left hg hz'.le]
  nlinarith [mul_pos hz' ha]

end Shells
#print axioms Shells.quadratic
#print axioms Shells.interior
#print axioms Shells.closure
