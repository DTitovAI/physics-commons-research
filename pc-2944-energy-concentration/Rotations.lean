import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.NormNum

/- Supplementary algebra for the fourth-tensor proof. -/
namespace RotationChecks

theorem double_bracket {R : Type*} [Ring R] (J B : R)
    (h : J * B * J = 0) :
    -(J*(J*B-B*J) - (J*B-B*J)*J) = -(J^2*B+B*J^2) := by
  calc
    _ = -(J^2*B+B*J^2) + J*B*J + J*B*J := by noncomm_ring
    _ = _ := by rw [h, add_zero, add_zero]

/-- A squared difference inequality for every commutator action. -/
theorem bracket_bound (a b c : ℝ) (ha : 0 ≤ a) (h : a ≤ b+c) :
    a^2 ≤ 2*b^2 + 2*c^2 := by
  have hs : a^2 ≤ (b+c)^2 := pow_le_pow_left₀ ha h 2
  nlinarith [sq_nonneg (b-c)]

/-- Fourth-degree average at 0, π/2, π/4, -π/4. -/
theorem fourth_average (A B C : ℝ) :
    (A^2 + B^2 + ((A+B+2*C)/2)^2 + ((A+B-2*C)/2)^2)/4 =
      3/8*(A^2+B^2) + A*B/4 + C^2/2 := by ring

theorem angle_bound (A B C : ℝ) (h : C^2 ≤ A*B) :
    3/8*(A^2+B^2) + A*B/4 + C^2/2 ≤ 3/8*(A^2+B^2) + 3/4*A*B := by linarith

/-- Rearrangement after summing over sites and displacements. -/
theorem delocalization (L P cross err : ℝ) (hL : 0 < L)
    (hs : L*P ≤ 3/4*(L*P) + 3/4*cross + L*err) (h : cross ≤ 1) :
    P ≤ 3/L + 4*err := by
  have h₁ : P - 4*err ≤ 3/L := by
    apply (le_div_iff₀ hL).mpr
    linarith
  linarith

/-- On R = t N² the k² term stays of order one, while R N k⁴ vanishes. -/
theorem scaling (t N k l p q : ℝ) (h : N*k = l) :
    N * (N^2*t*(k^2*(p+q) + N*k^4)) = N*t*l^2*(p+q) + t*l^4 := by
  rw [← h]
  ring

end RotationChecks
