import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

namespace WindingBounds

-- Constants in the transport-to-fraction step, after squaring Cauchy-Schwarz.
theorem large_fraction (η q loss : ℝ) (h : (η/2)^2 ≤ 2*q)
    (ex : loss ≤ η^2/16) : η^2/16 ≤ q - loss := by
  linarith

theorem series_bound (x : ℝ) (_lo : 0 ≤ x) (hi : x ≤ 1/2) :
    3 - 2*x ≤ 8*(1-x)^2 := by
  nlinarith [mul_nonneg (show 0 ≤ 1/2-x by linarith) (show 0 ≤ 10-8*x by linarith)]

theorem tilted (mean v θ L η err value : ℝ)
    (hm : -(η*θ*L)/8 ≤ mean) (hv : η*L/2 ≤ v)
    (ht : 0 ≤ θ) (he : -(η*θ*L)/8 ≤ err)
    (h : mean + v*θ + err ≤ value) :
    η*θ*L/4 ≤ value := by
  linarith [mul_le_mul_of_nonneg_right hv ht]

theorem fourth_labels (a b c d s t : ℝ) :
    a*t - 4*b*t + 3*b*(s^2-t) + 6*c*(2*t-s^2) + d*(3*s^2-6*t) =
    (a - 7*b + 12*c - 6*d)*t + 3*(b-2*c+d)*s^2 := by
  ring

-- Row-sum margin and the small balanced loop.
theorem high_margin (f : ℝ) (h : 2 ≤ f) :
    23/2 ≤ 20*(f-1)-17*f/4 := by linarith

theorem occupancy_bound (R h A n B gap radius : ℝ)
    (large : h*A < gap) (bound : radius ≤ R*h*A+n*h^2*B/8)
    (disk : h*A < gap → gap ≤ 2*radius) :
    gap ≤ 2*R*h*A + n*h^2*B/4 := by
  linarith [disk large]

-- Replacing either permitted substring preserves the ordered list.
def labels : List Nat → List Nat
  | [] => []
  | [_] => []
  | u :: v :: tail =>
      if u = v then u :: labels (v :: tail) else labels (v :: tail)

theorem short_move (tail : List Nat) :
    labels (1::0::0::1::0::1::tail) = labels (1::0::1::0::0::1::tail) := by
  simp [labels]

theorem long_move (tail : List Nat) :
    labels (1::0::0::0::1::0::1::tail) = labels (1::0::1::0::0::0::1::tail) := by
  simp [labels]

theorem append_context (a b : List Nat) (x : Nat)
    (h : labels (x::a) = labels (x::b)) (pre : List Nat) :
    labels (pre ++ x::a) = labels (pre ++ x::b) := by
  induction pre generalizing x a b with
  | nil => exact h
  | cons y ys ih =>
    apply ih (x := x) at h
    cases ys with
    | nil => simp [labels] at h ⊢; exact congrArg (fun z => if y=x then y::z else z) h
    | cons z zs =>
      simp only [List.cons_append, labels] at h ⊢
      rw [h]

end WindingBounds
