import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Analysis.Real.Pi.Bounds

/- Endpoint certificates for the written Gram-matrix argument. -/
namespace HeraldBounds
noncomputable def A (p : ℝ) := (17 + 99*p - 189*p^2 + 81*p^3)/128
noncomputable def B (p : ℝ) := (2-3*p)/8
noncomputable def cap : ℝ := 4385/16384

theorem polynomial (p : ℝ) (hp : 0 ≤ p) (hu : p ≤ 1/3) :
    (A p)^2 ≤ 4*B p*(cap-B p) := by
  let x := 3*p
  let y := 1-x
  have hx : 0 ≤ x := by unfold x; linarith
  have hy : 0 ≤ y := by unfold y x; linarith
  have h : 2 * 729 * 16384 * (4*B p*(cap-B p) - (A p)^2) =
      1139427*x*y^5 + 3657393*x^2*y^4 + 5107374*x^3*y^3 +
      3840372*x^4*y^2 + 1474767*x^5*y + 210681*x^6 := by
    unfold y x A B cap
    ring
  have nn : 0 ≤ 1139427*x*y^5 + 3657393*x^2*y^4 + 5107374*x^3*y^3 +
      3840372*x^4*y^2 + 1474767*x^5*y + 210681*x^6 := by positivity
  linarith

theorem high (p w : ℝ) (hp : 0 ≤ p) (hu : p ≤ 1/3) :
    A p*w + B p*(1-w^2) ≤ cap := by
  have hb : 0 < B p := by unfold B; linarith
  by_contra! h
  have hh := mul_pos hb (sub_pos.mpr h)
  nlinarith [polynomial p hp hu, sq_nonneg (2*B p*w - A p)]

theorem low (w : ℝ) : w/8 + (1-w^2)/4 ≤ cap := by
  unfold cap
  nlinarith [sq_nonneg (4*w-1)]

theorem compare (g : ℝ) (hg : 0 ≤ g) (hu : g ≤ cap) :
    g^2 ≤ 19228225/268435456 ∧ g^2 < 2/27 := by
  unfold cap at hu
  constructor
  · nlinarith [mul_nonneg (sub_nonneg.mpr hu) (show 0 ≤ 4385/16384+g by linarith)]
  · nlinarith [mul_nonneg (sub_nonneg.mpr hu) (show 0 ≤ 4385/16384+g by linarith)]

#print axioms high
#print axioms low
#print axioms compare
end HeraldBounds
