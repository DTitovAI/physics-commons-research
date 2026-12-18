import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/- Scalar identities used after the routing and the partial transpose. -/
namespace NoiseDepth

theorem decoder_square (a x y : ℝ) :
    (a*x+a^2*y)^2 + (a^2*x-a*y)^2 =
    (a^2+a^4)*(x^2+y^2) := by ring

theorem planar_factor (a : ℝ) :
    (a^4)^2*(a^2+a^4) = a^10*(1+a^2) := by ring

theorem hit_recurrence (s : ℝ) :
    4*(2*s) + 4*(4*(s^2-s)) = 4*((2*s)^2-2*s) := by ring

theorem strict_padding (L t : ℝ) (h : 1 ≤ L) (g : t < 3*L) :
    1+4*(L^2-L)+t < 4*L^2 := by linarith

theorem wait_budget (L : ℝ) (h : 64 ≤ L) :
    3*L-1 ≤ L^2/16 ∧
    1+4*(L^2-L)+(L^2/16-(3*L-1))-4*L^2 ≤ L^2/16 := by
  constructor
  · nlinarith [mul_nonneg (sub_nonneg.mpr h) (show 0 ≤ L by linarith)]
  · linarith

theorem gap (d m g : ℝ) (hm : d ≤ 3*m) (hg : g ≤ 2*d)
    (g0 : 0 ≤ g) : g/6 ≤ min m (g/2) := by
  exact le_min (by linarith) (by linarith)

theorem scalar_signal (a : ℝ) (k : 0 < a) (p : a < 1)
    (b c : ℕ) (h : b < c) (x : ℝ) (y : 1 ≤ a^c*x) (z : 0 < x) :
    1 < a^b*x := by
  have dec (i : ℕ) : a^(i+1) < a^i := by
    rw [pow_succ]
    exact mul_lt_of_lt_one_right (pow_pos k i) p
  have aux : ∀ j : ℕ, b+1 ≤ j → a^j < a^b := by
    intro j hj
    induction hj with
    | refl => exact dec b
    | step hj ih => exact lt_trans (dec _) ih
  exact lt_of_le_of_lt y (mul_lt_mul_of_pos_right (aux c h) z)

end NoiseDepth
