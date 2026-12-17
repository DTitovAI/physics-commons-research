import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity


namespace Contour

-- Multiply the completed dissipative form by 4m to avoid divisions.
theorem square (m a d t v y s : ℝ) :
    4*m*(a*(s+d*y)*(m*s+t*y)+v*y^2) =
      a*(2*m*s+(m*d+t)*y)^2+(4*m*v-a*(t-m*d)^2)*y^2 := by
  ring

theorem fiber_absorption (m r eps C V x y : ℝ)
    (hC : 0 ≤ C) (hmr : m*eps = 2*r)
    (hx : C*x^2 ≤ eps*V) :
    C*(m*x+r*y)^2-4*m*r*V ≤ 2*C*r^2*y^2 := by
  have h1 := mul_le_mul_of_nonneg_left hx (sq_nonneg m)
  have h2 := mul_nonneg hC (sq_nonneg (m*x-r*y))
  have h3 : m^2*eps*V=2*m*r*V := by
    calc
      _ = m * (m * eps) * V := by ring
      _ = _ := by rw [hmr]; ring
  nlinarith only [h1, h2, h3]

theorem absorb_mesh (D Q c d : ℝ) (hd : 0 < D)
    (hf : D^2 ≤ c*(Q+d*D)*D) (hk : 2*c*d ≤ 1) :
    D ≤ 2*c*Q := by
  have h1 : D ≤ c*(Q+d*D) := by
    apply le_of_mul_le_mul_right _ hd
    simpa [sq] using hf
  nlinarith [mul_le_mul_of_nonneg_right hk hd.le]

end Contour
