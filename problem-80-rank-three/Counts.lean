import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Analysis.Real.Pi.Bounds

/- Scalar certificate for the four-count tail in the two-port theorem. -/
namespace BellCounts

theorem endpoint (r : ℝ) (h : 0 ≤ r) (u : r ≤ 2/3) :
    r/12 ≤ r - r^2 + (12*r - 15/2)*(r^2/4) - 18*(r^2/4)^2 := by
  have e : 0 ≤ 2/3-r := by linarith
  have c : 0 ≤ 8 - 23*r + 24*r^2 - 9*r^3 - 2/3 := by
    nlinarith [sq_nonneg (2/3-r), mul_nonneg e (sq_nonneg (2/3-r))]
  nlinarith [mul_nonneg h c]

def tail (v z k : ℝ) := 2*(v+z)*(v*z+2*k) - 3*((v*z)^2+4*v*z*k+k^2)
noncomputable def overlap (v z : ℝ) := v*z+(1-v)*(1-z)/2

theorem counts (v z k : ℝ) (hv : 0 ≤ v) (hv' : v ≤ 1)
    (hz : 0 ≤ z) (hz' : z ≤ 1) (hk : 0 ≤ k) (hk' : k ≤ (1-v)*(1-z))
    (hl : 1/2 < overlap v z) :
    overlap v z + (2-v-z)/12 ≤ tail v z k := by
  unfold overlap at hl
  have hp : 0 < v+z := by
    by_contra! h
    have : v = 0 := by linarith
    rw [this] at hl
    linarith
  have hs : 4/3 ≤ v+z := by
    by_contra! h
    nlinarith [sq_nonneg (v-z), mul_pos hp (sub_pos.mpr h)]
  let r := 2-v-z
  let t := (1-v)*(1-z)
  have hr : 0 ≤ r := by unfold r; linarith
  have hr' : r ≤ 2/3 := by unfold r; linarith
  have ht : 0 ≤ t := le_trans hk hk'
  have ht' : t ≤ r^2/4 := by unfold t r; nlinarith [sq_nonneg (v-z)]
  have htr : t ≤ r/6 := by nlinarith [mul_nonneg hr (sub_nonneg.mpr hr')]
  have h0 : r/12 ≤ v*z*(r-3*t)-t/2 := by
    have ha : 5/12 ≤ v*z := by nlinarith
    have hrtt : r/2 ≤ r-3*t := by linarith
    nlinarith [mul_nonneg (sub_nonneg.mpr ha) (show 0 ≤ r-3*t by linarith)]
  have h1 : r/12 ≤ r - r^2 + (12*r - 15/2)*t - 18*t^2 := by
    have hq : 0 ≤ 15/2 - 12*r + 18*(t + r^2/4) := by
      nlinarith [sq_nonneg (r-4/3), mul_nonneg (sub_nonneg.mpr hr') (show 0 ≤ 6 - 9*r/2 by linarith)]
    nlinarith [endpoint r hr hr', mul_nonneg (sub_nonneg.mpr ht') hq]
  have a : 0 ≤ (t-k)*(v*z*(r-3*t)-t/2-r/12) :=
    mul_nonneg (sub_nonneg.mpr hk') (sub_nonneg.mpr h0)
  have b := mul_nonneg hk (sub_nonneg.mpr h1)
  have q : 0 ≤ 3*t*k*(t-k) := mul_nonneg (by positivity) (sub_nonneg.mpr hk')
  by_cases h : t = 0
  · have hk0 : k = 0 := by change k ≤ t at hk'; linarith
    rw [hk0]
    unfold tail overlap
    unfold t r at h0
    nlinarith
  · have htpos : 0 < t := lt_of_le_of_ne ht (Ne.symm h)
    by_contra! bad
    have bad' := mul_neg_of_pos_of_neg htpos (sub_neg.mpr bad)
    unfold tail overlap at bad'
    unfold t r at a b
    unfold t at q bad'
    linarith

#print axioms counts
end BellCounts
