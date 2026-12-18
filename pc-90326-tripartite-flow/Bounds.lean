import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace IntegralFaces

theorem residual_hall (u paid available : Int)
    (h : 2*u ≤ available) (hn : 0 ≤ paid) :
    2*(u-paid) ≤ available-paid := by linarith

theorem triple_assignment (a b c d : Int)
    (h : a+b+c=2*d) (ha : a ≤ d) (hb : b ≤ d) (hc : c ≤ d) :
    0 ≤ d-a ∧ 0 ≤ d-b ∧ 0 ≤ d-c ∧
    (d-b)+(d-c) = a ∧ (d-a)+(d-c)=b ∧ (d-a)+(d-b)=c ∧
    (d-a)+(d-b)+(d-c)=d := by
  refine ⟨?_,?_,?_,?_,?_,?_,?_⟩ <;> linarith

theorem two_lists (l r : Int) (hl : 2 ≤ l) (hr : 2 ≤ r)
    (h : l+r ≤ 4) : l=2 ∧ r=2 := by constructor <;> linarith

theorem gate_probe (f v : Int) : v*f - v*(1-f) = 2*v*f - v := by ring

theorem price_bound (d one half zero edge : Int)
    (h0 : 2*d ≤ half+zero) (h1 : zero ≤ edge) (h2 : 0 ≤ one) :
    2*d ≤ 2*one+half+edge := by linarith

end IntegralFaces
