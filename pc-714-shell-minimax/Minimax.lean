import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination

/- Algebra for PC-714, independent of the numerical certificate.
   The PDE and finite arithmetic verifier are not formalized in this file. -/
namespace ShellMinimax

def pairs (x y z : ℝ) := x*y+y*z+z*x

theorem p_bounds (x y z : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) (hz : 0 ≤ z)
    (h : x+y+z=3) : 0 ≤ pairs x y z ∧ pairs x y z ≤ 3 := by
  unfold pairs
  constructor
  · positivity
  · have h2 : (x+y+z)^2 = 9 := by rw [h]; norm_num
    nlinarith [sq_nonneg (x-y),sq_nonneg (y-z),sq_nonneg (z-x)]

theorem recover_fourth (x y z : ℝ) (h : x+y+z=3) :
    27/2 - 4*(3/8*(x^2+y^2+z^2)+pairs x y z/2) = pairs x y z := by
  unfold pairs
  have h2 : (x+y+z)^2 = 9 := by rw [h]; norm_num
  nlinarith

theorem leading_tangent (a b c : ℝ) (h : a+b+c=0) :
    2 * pairs a b c = -(a^2+b^2+c^2) := by
  have h2 : (a+b+c)^2=0 := by rw [h]; norm_num
  unfold pairs
  nlinarith

theorem worst_case (u v f e : ℝ) (h : u-v = 2*e) :
    e ≤ |u-f| ∨ e ≤ |v-f| := by
  by_cases h₁ : e ≤ |u-f|
  · exact Or.inl h₁
  · right
    linarith [le_abs_self (u-f),neg_le_abs (v-f)]

theorem midpoint (t b : ℝ) (hl : 0 ≤ t) (hr : t ≤ b) :
    |t-b/2| ≤ b/2 := by
  rw [abs_le]
  constructor <;> linarith

theorem edge_pair (u v c p q : ℝ) (h : q=(u+v)/2-c*p) :
    u-(c*p+q)=(u-v)/2 ∧ v-(c*p+q)=-(u-v)/2 := by
  constructor <;> linarith

theorem bootstrap (S L T x y : ℝ) (l : 0 ≤ L) (t : 0 ≤ T)
    (p : 0 ≤ y) (h : y ≤ x) (g : S+L*x+T*x*x < x) :
    S+L*y+T*y*y < x := by
  have b : T*y*y ≤ T*x*x := by
    have eq : T*y*y = T*y^2 := by ring
    have eq' : T*x*x = T*x^2 := by ring
    rw [eq, eq']
    exact mul_le_mul_of_nonneg_left (by nlinarith) t
  linarith [mul_le_mul_of_nonneg_left h l]

theorem ratio_check (R₂ R₄ : ℝ) (h₂ : (15285:ℝ)/10000 < R₂)
    (h₄ : R₄ < (155939:ℝ)/10000000) : 98*R₄ < R₂ := by
  linarith

end ShellMinimax

#print axioms ShellMinimax.p_bounds
#print axioms ShellMinimax.recover_fourth
#print axioms ShellMinimax.leading_tangent
#print axioms ShellMinimax.worst_case
#print axioms ShellMinimax.midpoint
#print axioms ShellMinimax.edge_pair
#print axioms ShellMinimax.bootstrap
#print axioms ShellMinimax.ratio_check
