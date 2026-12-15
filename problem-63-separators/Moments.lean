import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Analysis.Real.Pi.Bounds

/- Scalar identities in the separating-vertex argument.
   Combinatorial counts and stability are proved in proof.md. -/
namespace ForestMoments

theorem discriminant (a x y g : ℝ) :
    (a + a^2 - g)*(a + a*(x+y) + x*y + g)
      - a^2*(1+a+x+y+a*(x+y)+x*y+g)
    = a*x*y - g*(a*(x+y)+x*y) - g^2 := by ring

theorem strict_cap (a x y g : ℝ) (ha : 0 ≤ a) (hx : 0 < x) (hy : 0 < y)
    (h : g^2 + (a*(x+y)+x*y)*g ≤ a*x*y) :
    (x+y)*g < x*y := by
  by_contra! H
  have hg : 0 < g := by
    by_contra! ht
    have l := mul_nonpos_of_nonneg_of_nonpos (show 0 ≤ x+y by positivity) ht
    exact (not_le_of_gt (mul_pos hx hy)) (H.trans l)
  have h1 := mul_le_mul_of_nonneg_left H ha
  have h2 := mul_pos (mul_pos hx hy) hg
  nlinarith [sq_nonneg g]

theorem pair (a b u v s t : ℝ) :
    a+b-a*b - (u+s)*(1-b) - (v+t)*(1-a) - u*t-v*s-u*v-s*t
    = (a-u-s)+(b-v-t)-(a-u-s)*(b-v-t) := by ring

theorem triple (p q r a b c : ℝ) :
    p*(b+c)+q*(a+c)+r*(a+b)
    = ((q+r)+(p+r)+(p+q))*((b+c)+(a+c)+(a+b))/2 -
      ((q+r)*(b+c)+(p+r)*(a+c)+(p+q)*(a+b)) := by ring

theorem average (s h c : ℝ) :
    3*(h+3*s) - 3/2*(2*h+2*s+4*c) = 6*(s-c) := by ring

theorem difference (m x y h c : ℝ) :
    (1+m+m^2*y)*(1+m+m^2*x) -
      (1+m)*(1+m+m^2*(x+y) - m^2*(h+x*y+2*c) + m^3*(x*y-c))
    = m^2*(x*y+(1+m)*(h+(2+m)*c)) := by ring

theorem sign (m x y h c : ℝ) (hm : 0 < m) (hx : 0 < x) (hy : 0 < y)
   (hh : 0 ≤ h) (hc : 0 ≤ c) : 0 < m^2*(x*y+(1+m)*(h+(2+m)*c)) := by
  positivity

end ForestMoments
