import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

namespace SpinWindows

theorem product_factor (A B h g z w : ℝ) (hz : z = h + g) (hw : w = h * g) :
    (A - h * B) * (A - g * B) = A^2 - z*A*B + w*B^2 := by
  rw [hz,hw]
  ring

def Q (v w A B : ℝ) := A^2 + v*A*B + w*B^2

def prefixPair (v w : ℝ) : ℕ → ℝ × ℝ
  | 0 => (1, 0)
  | n+1 =>
    let p := prefixPair v w n
    (-v*p.1 - w*p.2, p.1)

theorem invariant (v w A B : ℝ) :
    Q v w (-v*A-w*B) A = w * Q v w A B := by
  unfold Q
  ring

theorem prefix_eval (v w : ℝ) (n : ℕ) :
    Q v w (prefixPair v w n).1 (prefixPair v w n).2 = w^n := by
  induction n with
  | zero => simp [prefixPair, Q]
  | succ k ih =>
    simp only [prefixPair, invariant, ih, pow_succ, mul_comm]

theorem maximal_root (v w : ℝ) (n : ℕ) :
    let p := prefixPair v w n
    (-w*p.2)^2 - v*(-w*p.2)*p.1 + w*p.1^2 = w^(n+1) := by
  dsimp only
  rw [pow_succ w n, ← prefix_eval v w n]
  unfold Q
  ring

theorem fraction_difference (v w x y t : ℝ) (h : (v-w*x)*x = 1)
    (g : (v-w*t)*y = 1) : x-y = w*x*y*(x-t) := by
  nlinarith only [congrArg (fun a => a * y) h, congrArg (fun a => a * x) g]

theorem tail_normalization (x y g d : ℝ) (hd : g*d = 2*x^2)
    (hy : y * (4*x^2) = d) : (g*y)*(4*x^2) = 2*x^2 := by
  rw [mul_assoc,hy,hd]

end SpinWindows
