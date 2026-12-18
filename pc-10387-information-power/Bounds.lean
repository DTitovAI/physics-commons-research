import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace Machine

-- Arithmetic checks over the rationals. These isolate finite identities.
theorem residence (f r c d b j : ℚ) (hf : f = j * (1 + b)) (hr : r = j * b) :
    c * f + d * r = j * (c + (c + d) * b) := by
  rw [hf, hr]
  ring

theorem uniform (x y : ℚ) : (x+y)^2 - 4*x*y = (x-y)^2 := by ring

theorem strict_time (t a b : ℚ) (ha : a < b) (hb : b ≤ t) :
    t+a < 2*t := by linarith

theorem ring_gap (a b : ℚ) (ha : 0 < a) (hab : a < b) :
    a+b < 2*b ∧ 2*b < 2*(a+b) := by constructor <;> linarith

theorem route_split (s t p v : ℚ) :
    (s*p)*(t*v) - (s*(1-p))*(t*(1-v)) = s*t*(p+v-1) := by ring

theorem fixed_odds (a b : ℚ) :
    a*(1+b)+b*(1+a)-(1+a)*(1+b)=a*b-1 := by ring

theorem two_clocks (s t k : ℚ) (hs : 0 < s) (ht : 0 < t)
    (h1 : s ≤ k) (h2 : t ≤ k) : 2*s*t ≤ k*(s+t) := by
  linarith only [mul_nonneg (sub_nonneg.mpr h1) ht.le, mul_nonneg (sub_nonneg.mpr h2) hs.le]

theorem shared (h j k : ℚ) (h1 : (h+1)*j = k) :
    ((h+1)/2)*j = k/2 := by linarith

end Machine
