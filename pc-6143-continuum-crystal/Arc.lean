import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/- Scalar steps of the arc, stationarity and strict comparison arguments. -/
namespace ContinuumArc

theorem small_diameter (u v w : ℝ) (hw : 3*w < 1)
    (lo : -w ≤ u) (hi : v ≤ w)
    (compatible : v-u ≤ w ∨ 1-w ≤ v-u) : v-u ≤ w := by
  rcases compatible with good | bad
  · exact good
  · linarith

theorem cell_separation (u v : ℝ)
    (lu : -(1/10:ℝ) ≤ u) (hu : u ≤ 1/10)
    (lv : -(1/10:ℝ) ≤ v) (hv : v ≤ 1/10) :
    v-u < 3/4 ∧ 3/4 < 1+v-u ∧ 1+v-u ≤ 6/5 ∧ 3/2 < 2+v-u := by
  constructor
  · linarith
  constructor
  · linarith
  constructor <;> linarith

theorem zero_loss (cost free pin l e : ℝ) (hl : 0 < l) (hp : 0 ≤ pin)
    (bound : cost + l * pin ≤ e) (c : free ≤ cost) (h : e ≤ free) :
    pin = 0 ∧ free = e := by
  have h0 : 0 ≤ l * pin := mul_nonneg hl.le hp
  have eq : l * pin = 0 := by linarith
  exact ⟨(mul_eq_zero.mp eq).resolve_left (ne_of_gt hl), by linarith⟩

theorem comparison_closes (d g : ℝ) (hn : 0 ≤ d) (eq : g = d)
    (strict : 0 < g → d < g) : d = 0 := by
  by_contra h
  have hp : 0 < d := lt_of_le_of_ne hn (Ne.symm h)
  have h' := strict (by linarith)
  linarith

theorem gradient_saturation (k f g w v : ℝ)
    (hw : 0 < w) (trial : w*k + v ≤ w*f + v)
    (hg : g ≤ k) (hf : f ≤ g) : k = g ∧ g = f := by
  have h : k ≤ f := le_of_mul_le_mul_left (by linarith : w * k ≤ w * f) hw
  constructor <;> linarith

end ContinuumArc
