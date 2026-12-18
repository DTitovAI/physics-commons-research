import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace Recycling

-- Signed-mass coefficient after clearing the denominator.
theorem repair (p m : Rat) (h : p*(1+m) ≤ 1) :
    0 ≤ 1-p-m*p := by linarith

theorem negative_step (m v : Rat) (h : 2*m+1=v) :
    2*(2*m+(m+1))+1=3*v := by linarith

-- A balanced splitter with M monitored taps. z is 1/M.
theorem fock (y z : Rat) (h : 4*y=1+(1-z)*y) :
    (3+z)*y=1 := by linarith

-- Equal-parity rows. t denotes the square of tanh(x).
theorem rows (p t c yp ym : Rat)
    (hp : 8*yp=4*p+(1-c)*yp+t*ym)
    (hm : 8*t*ym=4*p+(1-c)*yp+t*ym) :
    t*ym=yp ∧ (6+c)*yp=4*p := by
  constructor <;> linarith

-- Taking a strict improvement over the high-amplitude 1/4 benchmark.
theorem high (y : Rat) (h : 6*y=2) : 4*y>1 := by linarith

theorem contraction (d e : Rat) (hd : 0 ≤ d)
    (h : 2*e ≤ d) : e ≤ d := by linarith

end Recycling
