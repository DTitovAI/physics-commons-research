import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace RepeatedSection

-- Scalar identities and consequences. No quantum entropy assumptions are axiomatized.
theorem row_move (abcd abc bc ab b w : ℚ) :
    w*((abcd-abc)+(ab-b)) = w*(abcd-bc)+w*(ab+bc-b-abc) := by ring

theorem total_cost (s w q : ℚ) (hw : s*w=(s-1)*(s-2)) :
    s*(w*q)=(s-1)*(s-2)*q := by rw [← mul_assoc, hw]

theorem on_section (s m total port psi M w q : ℚ)
    (hh : m*(s*total-(s-1)*port) ≤ s*psi)
    (ht : s*psi = m*(s*total-(s-1)*port)+M+s*(w*q))
    (hw : s*w = (s-1)*(s-2)) :
    0 ≤ M+(s-1)*(s-2)*q := by
  rw [total_cost s w q hw] at ht
  linarith

theorem on_face (t p q r D : ℚ) (hp : 0 ≤ p) (hq : 0 ≤ q)
    (hz : p+q=0)
    (h : 0 ≤ -t*D+t*(t+3)/2*p+t*(t+1)/2*q+r+t*(t-1)*q) :
    t*D ≤ r := by
  have ep : p = 0 := by linarith
  have eq : q = 0 := by linarith
  rw [ep,eq] at h
  linarith

theorem add_ray (c L x y u v : ℚ) (hc : 0 ≤ c)
    (h : y ≤ L*x) (h' : v ≤ L*u) :
    y+c*v ≤ L*(x+c*u) := by
  have hh := mul_le_mul_of_nonneg_left h' hc
  linarith

end RepeatedSection
