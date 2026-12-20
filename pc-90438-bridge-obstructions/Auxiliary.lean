import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace LiquidBridge

theorem excess (W L T P A : ℝ) (hl : L < 4*P)
    (hw : L < W) (hs : 4*W+8*P-3*L ≤ 2*A) (hy : A ≤ W-L+T) :
    2*P < T-L ∧ 4*P+L/2 < T := by constructor <;> linarith

theorem height (p a x : ℝ) (pmax : p ≤ 22/7)
    (ha : 37/10 ≤ a) (lower : 2*a-p < x)
    (upper : x^2 < 35*(719/1000 : ℝ)^2) : False := by
  have b : 37/5-22/7 < x := by linarith
  have t : 0 < (x-(37/5-22/7))*(x+(37/5-22/7)) :=
    mul_pos (by linarith) (by linarith)
  nlinarith

theorem grid (l d c t : ℝ) (h : 1 ≤ l) (hd : l ≤ d)
    (hc : c ≤ 1) (ht : t ≤ c) :
    l^2+1-2*l*c ≤ d^2+1-2*d*t := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hd) (show 0 ≤ d+l-2*c by linarith),
    mul_nonneg (show 0 ≤ d by linarith) (sub_nonneg.mpr ht)]
end LiquidBridge
