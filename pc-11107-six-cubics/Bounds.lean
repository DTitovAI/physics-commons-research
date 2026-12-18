import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace TriangleFaces
variable {F : Type*} [Field F] [LinearOrder F] [IsStrictOrderedRing F]

omit [LinearOrder F] [IsStrictOrderedRing F] in
theorem lower_square (c x y ab t : F) :
    4*c*(x*(1-t)+y*t-c*t*(1-t)-ab)
      = (2*c*t-(c+x-y))^2-((c-x-y)^2-4*x*y+4*c*ab) := by
  ring

omit [LinearOrder F] [IsStrictOrderedRing F] in
theorem upper_at_left (c u v x y : F) :
    c*x*(1-u)+(1-c)*y*u-(c*x+(1-c)*u)*(c*v+(1-c)*y)
      = c*(x*(1-u-v)+(1-c)*(u-x)*(y-v)) := by
  ring

omit [LinearOrder F] [IsStrictOrderedRing F] in
theorem upper_at_right (c u v x y : F) :
    c*x*v+(1-c)*y*(1-v)-(c*x+(1-c)*u)*(c*v+(1-c)*y)
      = (1-c)*(y*(1-u-v)+c*(u-x)*(y-v)) := by
  ring

theorem reversed_interval (c x u v y : F) (hc : 0 < c) (hx : 0 ≤ x)
    (h : 1 < u+v) (ha : x+v ≤ 1) (hb : u+y ≤ 1) :
    x*(1-u-v)+c*(u-x)*(y-v) < 0 := by
  have h1 : x*(1-u-v) ≤ 0 := mul_nonpos_of_nonneg_of_nonpos hx (by linarith)
  have h2 : c*(u-x)*(y-v) < 0 :=
    mul_neg_of_pos_of_neg (mul_pos hc (by linarith)) (by linarith)
  exact add_neg_of_nonpos_of_neg h1 h2

omit [LinearOrder F] [IsStrictOrderedRing F] in
theorem lower_sum (a b t : F) :
    a*(1-t)+b*t-t*(1-t)-2*a*b = -(t-a)*(1-t-b)-a*b := by
  ring

omit [LinearOrder F] [IsStrictOrderedRing F] in
theorem upper_sum (a b t : F) :
    a*(1-t)+b*t-2*a*b = a*(1-t-b)+b*(t-a) := by
  ring

omit [LinearOrder F] [IsStrictOrderedRing F] in
theorem discriminant_patch (s : F) :
    (3*s-s-s)^2-4*s*s+4*(3*s)*(2*s)*(2*s) = 3*s^2*(16*s-1) := by
  ring

theorem sampling_margin (a K t : F) (ha : 0 < a) (h : a < K)
    (ht : 2*K^2*t = a^2) : K*t < a := by
  have hk : 0 < K := by linarith
  apply lt_of_mul_lt_mul_left _ (show 0 ≤ 2*K by linarith)
  nlinarith only [ht, mul_pos ha hk, mul_pos ha (sub_pos.mpr h)]

end TriangleFaces
