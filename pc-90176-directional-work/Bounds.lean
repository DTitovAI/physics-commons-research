import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace ContactWork

variable {F : Type*} [Field F] [LinearOrder F] [IsStrictOrderedRing F]

theorem work_defect (P M W h : F)
    (hp : 0 ≤ P) (hm : P ≤ M) (ht : W ≤ 0)
    (hh : 0 ≤ h) (hb : 1000*(M-h*W) ≤ 999*P) : P = 0 := by
  linarith [mul_nonpos_of_nonneg_of_nonpos hh ht]

theorem no_atom (energy normal tangential d : F)
    (hp : 0 ≤ energy) (hn : 0 ≤ normal) (ht : tangential ≤ 0)
    (hd : 0 ≤ d) (h : energy = -normal + d*tangential) : energy = 0 := by
  linarith [mul_nonpos_of_nonneg_of_nonpos hd ht]

theorem mean_bounds (a b s : F) (hs : 0 ≤ s) (ht : s ≤ 1) :
    (a*s+b*(1-s))^2 ≤ a^2*s+b^2*(1-s) := by
  have h := mul_nonneg (mul_nonneg hs (sub_nonneg.mpr ht)) (sq_nonneg (a-b))
  linarith

theorem scalar_schur (t B c u v x y z H : F)
    (ht : 0 < t) (hd : 0 < t*B-c^2)
    (h : B*u^2 - 2*c*u*v + t*v^2 ≤ 4*H*(t*B-c^2)) :
    z*(u*x+v*y) - (t*x^2+2*c*x*y+B*y^2) ≤ H*z^2 := by
  set D := t*B-c^2 with defD
  have id : 4*t*D*(H*z^2 - (z*(u*x+v*y) - (t*x^2+2*c*x*y+B*y^2))) =
      D*(2*t*x+2*c*y-u*z)^2 +
      (2*D*y-(t*v-c*u)*z)^2 +
      t*(4*H*D - (B*u^2 - 2*c*u*v+t*v^2))*z^2 := by
    rw [defD]
    ring
  have a := mul_nonneg hd.le (sq_nonneg (2*t*x+2*c*y-u*z))
  have b := sq_nonneg (2*D*y-(t*v-c*u)*z)
  have hh : 0 ≤ 4*H*D - (B*u^2 - 2*c*u*v+t*v^2) := sub_nonneg.mpr h
  have g := mul_nonneg (mul_nonneg ht.le hh) (sq_nonneg z)
  have pos : 0 < 4*t*D := mul_pos (mul_pos (by norm_num) ht) hd
  by_contra! hbad
  have bad := mul_neg_of_pos_of_neg pos (sub_neg.mpr hbad)
  rw [id] at bad
  exact (not_lt_of_ge (add_nonneg (add_nonneg a b) g)) bad

theorem taylor_bound : (1019 : ℚ)/19 < 153527/2835 := by norm_num

end ContactWork
