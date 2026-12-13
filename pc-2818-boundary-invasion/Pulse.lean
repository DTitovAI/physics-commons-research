import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith

/- Auxiliary algebra for the control argument. No claim of a formal SDE proof. -/
namespace ResonantChain

theorem predecessor_det (I s c : ℝ) (h : s^2 + c^2 = 1) :
    (-2*I*s)*(-2*I*s) - (-2*I*c)*(2*I*c) = 4*I^2 := by
  calc
    _ = 4*I^2*(s^2+c^2) := by ring
    _ = _ := by rw [h]; ring

theorem recover_predecessor (x y c s : ℝ) (h : s^2 + c^2 = 1) :
    (c*(2*(x*c+y*s)) + s*(2*(x*s-y*c)), s*(2*(x*c+y*s)) - c*(2*(x*s-y*c))) =
    (2*x, 2*y) := by
  apply Prod.ext
  · change c*(2*(x*c+y*s)) + s*(2*(x*s-y*c)) = 2*x
    calc
      _ = 2*x*(s^2+c^2) := by ring
      _ = _ := by rw [h]; ring
  · change s*(2*(x*c+y*s)) - c*(2*(x*s-y*c)) = 2*y
    calc
      _ = 2*y*(s^2+c^2) := by ring
      _ = _ := by rw [h]; ring

theorem kick_identity (C S y : ℝ) (h : C^2 - S^2 = 1) :
    (C+S*y)^2 - (S+C*y)^2 = 1-y^2 := by
  calc
    _ = (C^2-S^2)*(1-y^2) := by ring
    _ = _ := by rw [h]; ring

theorem kick_strict (C S y : ℝ) (hp : 0 < S) (hy : y^2 < 1) :
    y*(C+S*y) < S+C*y := by
  nlinarith [mul_pos hp (sub_pos.mpr hy)]

theorem bath_singularity (a t : ℝ) :
    -a*t + (a*(a+1)/2)*(t/2) = -a*t*(3-a)/4 := by ring
end ResonantChain
