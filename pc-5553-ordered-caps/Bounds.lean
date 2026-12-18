import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace OrderedCaps

theorem next_bit (x y c : Bool) :
    (c != ((x != y) && (c != x))) = (if x = y then c else x) := by
  cases x <;> cases y <;> cases c <;> rfl

-- Two local products and two cross products in XOR shares.
theorem shared_mul (a b c d : Bool) :
    ((a != b) && (c != d)) = (((a && c) != (b && d)) != ((a && d) != (b && c))) := by
  cases a <;> cases b <;> cases c <;> cases d <;> rfl

def parity (x y a b : Bool) : Bool :=
  (((x && !a) && (y && !b)) != (a != b))

theorem nonpolar {a b : Bool} (h : (a && b) = false) :
    parity true true a b = true := by
  cases a <;> cases b <;> first | rfl | contradiction

theorem left_pole (y b : Bool) : parity false y false b = b := by
  cases y <;> cases b <;> rfl

theorem right_pole (x a : Bool) : parity x false a false = a := by
  cases x <;> cases a <;> rfl

variable {F : Type*} [Field F]

theorem cap_identity (c w s a : F) (hs : s^2 = 1-c^2) (ha : a^2 = 1-w^2) :
    (c-w)^2 + s^2*a^2 = (1-c*w)^2 := by
  rw [hs, ha]
  ring

theorem low_square (x y : F) :
    (1-x)^2 + 2*x*(1-x)*(1-y) + x^2*(1-y)^2 = (1-x*y)^2 := by ring

theorem born_numerator (m l t : F) :
    (m-l)^2 + 2*l*m*(1-t) = m^2+l^2-2*l*m*t := by ring

theorem collision_bound [LinearOrder F] [IsStrictOrderedRing F] (m q : F) (hm : 0 < m)
    (h : m^2 ≤ 5*m*(2*q)) : m ≤ 10*q := by
  by_contra! hlt
  nlinarith [mul_pos hm (sub_pos.mpr hlt)]

theorem marginal_slack :
    (1/2 + 5/64 + (22/7)/8 : ℚ) < 1 - (1/1024)^2 := by norm_num

theorem free_mass :
    (1/4 + 4*(1/1024)^2 + (1/32)^3 + 4/1024 : ℚ) < (1 - (1/1024)^2)/3 := by
  norm_num

end OrderedCaps
