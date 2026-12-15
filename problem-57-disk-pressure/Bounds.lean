import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Analysis.Real.Pi.Bounds
import Mathlib.Analysis.SpecialFunctions.Log.Basic

namespace Disks

theorem eulerBudget (area a n edges slope : ℝ)
    (h : edges ≤ 6*n) (hs : slope ≤ 0) :
    area - a*n - slope*(edges-6*n) ≤ area - a*n := by
  linarith [mul_nonneg_of_nonpos_of_nonpos hs (sub_nonpos.mpr h)]

theorem integerGap : (1:ℝ)/100000 < 27/(4*7^4) := by norm_num
theorem angularGap : (1:ℝ)/100000 < (19/20)*(1/20)^2/32 := by norm_num
theorem rectangle : (11:ℝ)/20 * (3/5) + 1/10 < 1/2 := by norm_num

theorem support (s e : ℝ) (small : e < 1/100000)
    (cost : min (s-1/2) (1/20) / 5 ≤ e) :
    2*s ≤ 1 + 10*e := by
  rcases le_total (s-1/2) (1/20) with h|h
  · rw [min_eq_left h] at cost
    linarith
  · rw [min_eq_right h] at cost
    linarith

theorem pairCost (e r t : ℝ) (hr : r ≤ 1+10*e) (ht : t ≤ 1+10*e) :
    (r+t-2)/20 ≤ e := by linarith

theorem gapUpper (a b c d e f t : ℝ) (sum : a+b+c+d+e+f=2*Real.pi)
    (hb : Real.pi/3-25*t ≤ b) (hc : Real.pi/3-25*t ≤ c)
    (hd : Real.pi/3-25*t ≤ d) (he : Real.pi/3-25*t ≤ e)
    (hf : Real.pi/3-25*t ≤ f) : a ≤ Real.pi/3+125*t := by linarith

theorem tilt (u t a area n err : ℝ) (ht : 0 ≤ t)
    (h : err ≤ area-a*n) :
    u*n-t*area ≤ (u-a*t)*n-t*err := by
  nlinarith [mul_le_mul_of_nonneg_left h ht]

theorem minusTilt (u a area m l l2 : ℝ) :
    u/2*(a*area-m)+a*area*((u/2-2*(l-l2))-(u-2*l))
    = 2*a*area*l2-u*m/2 := by ring

theorem plusTilt (u a area m b l lb : ℝ) :
    -(b-1)*u*(a*area-m)+a*area*((b*u-2*(l+lb))-(u-2*l))
    = -2*a*area*lb+(b-1)*u*m := by ring

theorem rotationSym (x y : ℝ) (unit : x^2+y^2=1) :
    2*(1-x) = (x-1)^2+y^2 := by nlinarith

theorem massMatrix (a b c : ℝ) :
    (a^2+b^2+c^2)/12 ≤ (a^2+b^2+c^2+a*b+b*c+c*a)/6 := by
  nlinarith [sq_nonneg (a+b+c)]

#print axioms eulerBudget
#print axioms support
#print axioms gapUpper
#print axioms tilt
#print axioms massMatrix
end Disks
namespace Pressure

def rot : ℝ × ℝ → ℝ × ℝ := fun (x,y) => (-y,x+y)
def normSq (p : ℝ × ℝ) : ℝ := p.1^2 + p.1*p.2 + p.2^2
def twiceDot (p q : ℝ × ℝ) : ℝ :=
  p.1*(2*q.1+q.2)+p.2*(q.1+2*q.2)

theorem fullTurn (p : ℝ × ℝ) :
    rot (rot (rot (rot (rot (rot p))))) = p := by
  rcases p with ⟨x,y⟩
  apply Prod.ext <;> simp [rot]

theorem dotInvariant (p q : ℝ × ℝ) :
    twiceDot (rot p) (rot q) = twiceDot p q := by
  simp [rot, twiceDot]
  ring

theorem noShortOrbit (p : ℝ × ℝ) (h : normSq p=1) :
    rot p ≠ p ∧ rot (rot p) ≠ p ∧ rot (rot (rot p)) ≠ p := by
  rcases p with ⟨x,y⟩
  simp only [normSq] at h
  refine ⟨?_,?_,?_⟩ <;> intro hh <;> simp [rot] at hh <;>
    obtain ⟨e,f⟩ := hh <;>
    have hx : x=0 := by linarith
  all_goals
    have hy : y=0 := by linarith
    rw [hx,hy] at h
    norm_num at h

theorem projectionLoss (u x v : ℝ) (hu : 0 < u)
    (hh : u^2 ≤ u^2+2*u*x+v) (err : v ≤ u) :
    -1/2 ≤ x := by
  apply le_of_mul_le_mul_left _ hu
  linarith

theorem averagedEdge (n q a t b : ℝ) (hn : 0 < n) (hb : 6*n*b ≤ 2*q)
    (hq : q ≤ n*(3*a/2+3*t)) : b ≤ a/2+t := by
  apply le_of_mul_le_mul_left _ hn
  linarith

theorem entropyStep (a t : ℝ) (hp : 0 < a/2+t) :
    2*Real.log (a/2+t)-a ≤ -2+2*t := by
  linarith [Real.log_le_sub_one_of_pos hp]

theorem densitySqueeze (u a p q d r e : ℝ)
    (ha : 0 < a)
    (hr : r*(d*u) ≤ q-p) (h : a*(q-p) ≤ d*u-2*Real.log (1+d)+e) :
    2*Real.log (1+d)-e ≤ d*(u*(1-a*r)) := by
  linarith [mul_le_mul_of_nonneg_left hr ha.le]

#print axioms noShortOrbit
#print axioms averagedEdge
#print axioms entropyStep
#print axioms densitySqueeze
end Pressure
