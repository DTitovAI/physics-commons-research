import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/- Scalar parts of the planar argument and of the record-budget test.
   No PDE or multiplier theorem is formalized in this file. -/
namespace IncrementControl

theorem strains (a b c d : ℝ) :
    let f := (a+b+c+d)/4
    let g := (a-b-c+d)/4
    f-g=(b+c)/2 ∧ (f+g-2*a)/3=(d/3-a)/2 := by
  dsimp only
  constructor <;> ring

theorem half_curl_symbol (i j u v : ℝ) :
    (3*i^2-j^2)*(j*u+i*v)/2 + 6*i*j*(j*v/3-i*u)/2
      = (3*i^2+j^2)*(i*v-j*u)/2 := by ring

theorem coefficient_lengths (t : ℝ) (ht : t^2=1/3) :
    t^2 + (1/3:ℝ)^2=(2/3:ℝ)^2 ∧
    (-t)^2 + (1/3:ℝ)^2=(2/3:ℝ)^2 := by
  constructor <;> nlinarith

theorem stencil (a b c d e f g h i j : ℝ) :
    let P := c-a
    let PE := e-c
    let PF := g-i
    let Q := (i+j-a-b)/2
    let QE := (g+h-c-d)/2
    let R := (j-i-d+c)/2
    let RE := (h-g-f+e)/2
    f-2*d+b = (PE-P)-2*(PF-P)+2*(QE-Q)-2*(RE-R) := by
  dsimp only
  ring

theorem rotation_estimate (t y l c k : ℝ)
    (h : t ≤ y/2 + c*l) (hd : y ≤ k*t) (hk : k < 2) :
    t ≤ c*l/(1-k/2) := by
  rw [le_div_iff₀ (show 0 < 1-k/2 by linarith)]
  linarith

theorem centered_product (a b x y : ℝ) :
    (a-x)*(b-y)=a*b-x*b-y*a+x*y := by ring

theorem rarity_margin (p q h z b : ℝ)
    (hp : 0 < p) (hq : 0 < q) (hh : z < q*h)
    (hb : p*h < b) : p*z < q*b := by
  nlinarith [mul_lt_mul_of_pos_left hh hp,mul_lt_mul_of_pos_left hb hq]

theorem high_cutoff_margin (z e : ℝ) (hz : 0 < z) (he : 0 < e) :
    z < (1+e)*z := by nlinarith

theorem low_cutoff_margin (z e q : ℝ) (hz : z < q) (he : 0 < e) :
    z < q*e+(1-e)*z := by nlinarith

end IncrementControl
