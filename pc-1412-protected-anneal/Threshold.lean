import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace CoolingBound
variable {R : Type} [Ring R]

-- Twice the adjoint dissipator, d denotes the adjoint of L.
theorem dissipator (d L O : R) :
    2*(d*O*L) - (d*L*O+O*d*L) = d*(O*L-L*O)+(d*O-O*d)*L := by
  noncomm_ring

theorem lowColumns (d L O g : R) (h : (O*L-L*O)*g=0)
    (h' : (d*O-O*d)*(L*g)=0) :
    (2*(d*O*L) - (d*L*O+O*d*L))*g=0 := by
  rw [dissipator, add_mul, mul_assoc, h, mul_zero, mul_assoc, h', add_zero]

theorem twoSided (x g : R) (h : x*g=0) (h' : g*x=0) :
    (1-g)*x*(1-g)=x := by
  rw [sub_mul, one_mul, h', sub_zero, mul_sub, mul_one, h, sub_zero]

theorem radius (u b m : ℝ) (hu : u ≤ m/64) (hb : 128*b ≤ m)
    (hm : 0<m) : 2*u+4*b < m/12 ∧ 4*u < m/12 := by
  constructor <;> linarith

theorem reset (x m r : ℝ) (hx : x ≤ m) (hr : r ≤ m/256)
    (hm : 0 ≤ m) : x/256 + (1-1/256)*r ≤ m/128 := by
  linarith

end CoolingBound
#print axioms CoolingBound.dissipator
#print axioms CoolingBound.lowColumns
#print axioms CoolingBound.twoSided
#print axioms CoolingBound.radius
#print axioms CoolingBound.reset
