import Mathlib.Algebra.Order.Field.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/- Auxiliary inequalities for a period-two chain. The separate registered
   square-lattice statement is not proved by these lemmas. -/
namespace ThermalEdge
variable {K : Type*} [Field K]

theorem edge (q p : K) (hp : p * (1 + q^2) = 2*q) :
    (1+q^2) * (p-q-2*p*q) = q * (1-4*q-q^2) := by
  calc
    _ = q*(1-4*q-q^2)+(1-2*q)*(p*(1+q^2)-2*q) := by ring
    _ = _ := by rw [hp]; ring

theorem difference (a b c d x y : K) :
    (a+b*y+c*y^2+d*y^3) - (a+b*x+c*x^2+d*x^3) =
    (y-x)*(b+c*(x+y)+d*(x^2+x*y+y^2)) := by ring

variable [LinearOrder K] [IsStrictOrderedRing K]

theorem increasing (a b c d x y : K)
    (hc : c ≤ 0) (hd : d ≤ 0) (h : 0 < b+8*c+48*d)
    (hx : 0 ≤ x) (hxy : x < y) (hy : y ≤ 4) :
    a+b*x+c*x^2+d*x^3 < a+b*y+c*y^2+d*y^3 := by
  have hs : x+y ≤ 8 := by linarith
  have ht : x^2+x*y+y^2 ≤ 48 := by
    have h1 := mul_le_mul_of_nonneg_left (show x ≤ 4 by linarith) hx
    have h2 := mul_le_mul_of_nonneg_left hy hx
    have h3 := mul_le_mul_of_nonneg_left hy (show 0 ≤ y by linarith)
    nlinarith
  have hc' := mul_nonneg_of_nonpos_of_nonpos hc (sub_nonpos.mpr hs)
  have hd' := mul_nonneg_of_nonpos_of_nonpos hd (sub_nonpos.mpr ht)
  have pos : 0 < b+c*(x+y)+d*(x^2+x*y+y^2) := by linarith
  apply sub_pos.mp
  rw [difference]
  exact mul_pos (sub_pos.mpr hxy) pos
end ThermalEdge
