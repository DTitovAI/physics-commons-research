import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/- Only the scalar part of the separability argument.
   No assumption that APPT implies separability is made here. -/
namespace PhasePrice
set_option maxHeartbeats 1500000

private theorem seg (a b l u x : ℝ) (hl : l ≤ x) (hu : x ≤ u)
    (L : 0 ≤ a + b*l) (U : 0 ≤ a + b*u) : 0 ≤ a + b*x := by
  rcases le_total 0 b with hb|hb
  · linarith only [L, mul_nonneg hb (sub_nonneg.mpr hl)]
  · linarith only [U, mul_nonneg (neg_nonneg.mpr hb) (sub_nonneg.mpr hu)]

private theorem strip (a b c v w l : ℝ)
    (hw : 0 ≤ w) (hv : w ≤ v) (hm : v ≤ 2/3)
    (hl : l ≤ v+w) (hu : v+w ≤ 1)
    (h1 : 0 ≤ a + (b+c)*l/2) (h2 : 0 ≤ a + b*l)
    (h3 : 0 ≤ a + b*2/3) (h4 : 0 ≤ a + b*2/3 + c/3)
    (h5 : 0 ≤ a + (b+c)/2) : 0 ≤ a + b*v + c*w := by
  have L := seg a ((b+c)/2) l 1 (v+w) hl hu (by linarith only [h1]) (by linarith only [h5])
  rcases le_total (v+w) (2/3) with ht|ht
  · have U := seg a b l (2/3) (v+w) hl ht h2 (by linarith only [h3])
    have H := seg (a+c*(v+w)) (b-c) ((v+w)/2) (v+w) v
      (by linarith) (by linarith) (by linarith only [L]) (by linarith only [U])
    linarith only [H]
  · have U := seg (a+(b-c)*2/3) c (2/3) 1 (v+w) ht hu
      (by linarith only [h3]) (by linarith only [h4])
    have H := seg (a+c*(v+w)) (b-c) ((v+w)/2) (2/3) v
      (by linarith) hm (by linarith only [L]) (by linarith only [U])
    linarith only [H]

private theorem smallTri (a b c v w : ℝ)
    (hw : 0 ≤ w) (hv : w ≤ v) (ht : v+w ≤ 1/3)
    (h1 : 0 ≤ a) (h2 : 0 ≤ a + b/3) (h3 : 0 ≤ a + (b+c)/6) :
    0 ≤ a + b*v + c*w := by
  linarith only [mul_nonneg (show 0 ≤ 1-3*(v+w) by linarith) h1,
    mul_nonneg (show 0 ≤ 3*(v-w) by linarith) h2, mul_nonneg (show 0 ≤ 6*w by linarith) h3]

/-- The nine evaluations suffice on the whole price domain, including the kink. -/
theorem nine (a b c d e q v w h : ℝ) (he : e ≤ 0)
    (hw : 0 ≤ w) (hv : w ≤ v) (hm : 3*v ≤ 2*q)
    (hu : v+w ≤ 1) (hq : q ≤ 1) (hl : h ≤ q) (hk : h ≤ 1/2+3*(v+w)/2)
    (P0 : 0 ≤ a)
    (P1 : 0 ≤ a+(b+e)/2)
    (P2 : 0 ≤ a+3*(b+e)/4+(c+d)/2)
    (P3 : 0 ≤ a+b+e/2)
    (P4 : 0 ≤ a+b+e+(c+d)/6)
    (P5 : 0 ≤ a+b+e+c/3)
    (P6 : 0 ≤ a+b+e+(c+d)/2)
    (P7 : 0 ≤ a+b+e+2*c/3)
    (P8 : 0 ≤ a+b+e+2*c/3+d/3) :
    0 ≤ a+b*q+c*v+d*w+e*h := by
  have VM : v ≤ 2/3 := by linarith
  have L := strip a (c+3*(b+e)/2) d v w 0 hw hv VM (by linarith) hu
    (by linarith only [P0]) (by linarith only [P0]) (by linarith only [P7])
    (by linarith only [P8]) (by linarith only [P2])
  have dq := mul_nonneg (neg_nonneg.mpr he) (sub_nonneg.mpr hl)
  rcases le_total (1/3) (v+w) with ht|ht
  · have U := strip (a+b+e) c d v w (1/3) hw hv VM ht hu
      (by linarith only [P4]) (by linarith only [P5]) (by linarith only [P7])
      (by linarith only [P8]) (by linarith only [P6])
    have H := seg (a+c*v+d*w) (b+e) (3*v/2) 1 q (by linarith only [hm]) hq
      (by linarith only [L]) (by linarith only [U])
    linarith only [H,dq]
  · have K := smallTri (a+(b+e)/2) (c+3*(b+e)/2) (d+3*(b+e)/2) v w hw hv ht
      P1 (by linarith only [P5]) (by linarith only [P4])
    rcases le_total q (1/2+3*(v+w)/2) with hk'|hk'
    · have H := seg (a+c*v+d*w) (b+e) (3*v/2) (1/2+3*(v+w)/2) q
        (by linarith only [hm]) hk' (by linarith only [L]) (by linarith only [K])
      linarith only [H,dq]
    · have U := smallTri (a+b+e/2) (c+3*e/2) (d+3*e/2) v w hw hv ht
        P3 (by linarith only [P5]) (by linarith only [P4])
      have H := seg (a+c*v+d*w+e*(1/2+3*(v+w)/2)) b (1/2+3*(v+w)/2) 1 q hk' hq
        (by linarith only [K]) (by linarith only [U])
      linarith only [H, mul_nonneg (neg_nonneg.mpr he) (sub_nonneg.mpr hk)]

/-- Reordered spectral bounds for the nine points. The last two points repeat the sixth. -/
theorem spectra (a b c d e f g h i : ℝ) (ab : b ≤ a) (bc : c ≤ b) (cd : d ≤ c)
    (de : e ≤ d) (ef : f ≤ e) (fg : g ≤ f) (gh : h ≤ g) (hi : i ≤ h) (ip : 0 ≤ i)
    (T : 0 ≤ -2*a+g+2*h+4*i)
    (U : 0 ≤ -30*a-12*b-10*c+4*d+10*e+12*f+25*g+30*h+36*i) :
    (17/114*i ≤ 3*i) ∧
    (17/114*i ≤ (-a-b+f+g+h+5*i)/2) ∧
    (17/114*i ≤ (-4*a-b-c-d+2*e+2*f+5*g+5*h+5*i)/4) ∧
    (17/114*i ≤ (-a-b+f+g+2*h+4*i)/2) ∧
    (17/114*i ≤ (-5*a-5*b-2*c+d+e+4*f+7*g+7*h+10*i)/6) ∧
    (17/114*i ≤ (-3*a-2*b-c+e+2*f+3*g+4*h+5*i)/3) ∧
    (17/114*i ≤ (-2*a-b-c+e+f+2*g+3*h+3*i)/2) := by
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  all_goals linarith
#print axioms nine
#print axioms spectra
end PhasePrice
