import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

namespace CoherentFront

theorem work (p : ℝ) (hp : 0 < p) :
    (1 + 2*p*(1/p^2)) * (2*p/(2+p)) = 2 := by
  have h : 0 < 2+p := by linarith
  field_simp
  ring

theorem bounds (p : ℝ) (hp : 0 < p) (hu : p < 1) :
    0 < 2*p/(2+p) ∧ 2*p/(2+p) ≤ p ∧ 0 < 2-p-p^2 := by
  have h : 0 < 2+p := by linarith
  refine ⟨div_pos (by linarith) h, ?_, ?_⟩
  · apply (div_le_iff₀ h).mpr
    nlinarith
  · nlinarith

theorem traceControl (s r t : ℝ) (h : s = 16*t - 8*r)
    (hu : r ≤ t) (hl : 0 ≤ r) : 8*t ≤ s ∧ s ≤ 16*t := by
  constructor <;> linarith

theorem weight (p u v : ℝ) (circle : u^2 + v^2 = 1) :
    (1-p+p*u)^2 + (p*v)^2 = 1-p*(1-p)*((1-u)^2+v^2) := by
  have h := congrArg (fun a : ℝ => p*a) circle
  linarith

end CoherentFront
