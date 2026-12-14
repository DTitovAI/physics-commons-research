import Mathlib.Analysis.SpecialFunctions.Trigonometric.ArctanDeriv
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.Real.Pi.Bounds
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.NormNum

/-!
Scalar checks for the logarithmic test. The integral identities, function
spaces and known lower construction are in the written proof.
-/
noncomputable section
open Real
namespace WallAudit

def prim (b z : ℝ) := Real.arctan (z / b) / b

theorem prim_dz (b z : ℝ) (hb : 0 < b) :
    HasDerivAt (prim b) (1 / (b^2 + z^2)) z := by
  have hn : b^2 + z^2 ≠ 0 := by positivity
  have hd := ((hasDerivAt_id' z).div_const b).arctan.div_const b
  convert hd using 1
  · rfl
  · field_simp

theorem prim_db (b z : ℝ) (hb : 0 < b) :
    HasDerivAt (fun s => prim s z)
       (- (Real.arctan (z / b) + (z / b) / (1+(z / b)^2)) / b^2) b := by
  have h := ((hasDerivAt_const b z).div (hasDerivAt_id' b) hb.ne').arctan
  convert h.div (hasDerivAt_id' b) hb.ne' using 1
  · rfl
  · simp only [Pi.div_apply]
    field_simp
    ring

theorem primitiveFactor (q : ℝ) :
    HasDerivAt (fun x => Real.arctan x + x / (1+x^2)) (2 / (1+q^2)^2) q := by
  have h := (hasDerivAt_id' q).div ((hasDerivAt_const q (1 : ℝ)).add
    ((hasDerivAt_id' q).pow 2)) (by change 1+q^2 ≠ 0; positivity)
  convert (Real.hasDerivAt_arctan q).add h using 1
  simp only [Pi.add_apply, Pi.pow_apply]
  field_simp
  ring

theorem advectivePrimitive (a b z : ℝ) (hb : 0 < b) :
    HasDerivAt (fun x => a^2 * prim b x) (a^2 / (b^2+z^2)) z := by
  simpa only [mul_one_div] using (prim_dz b z hb).const_mul (a^2)

theorem beta_dz (a b z : ℝ) (ha : 0 < a) (hb : 0 < b) :
    HasDerivAt (fun t => log (a^2 + t^2) - log (b^2 + t^2))
      (2*z/(a^2+z^2)-2*z/(b^2+z^2)) z := by
  have hh (c : ℝ) (hc : 0 < c) := ((hasDerivAt_const z (c^2)).add
    ((hasDerivAt_id' z).pow 2)).log (by change c^2+z^2 ≠ 0; positivity)
  convert (hh a ha).sub (hh b hb) using 1
  simp only [Pi.add_apply, Pi.pow_apply]
  ring

theorem cancellation (x y v c : ℝ) :
    (-y) * (c*x) + x * (c*y-v) = -(v*x) := by ring

theorem kernel (A B : ℝ) (hb : 0 < B) (ha : B ≤ A) :
    0 ≤ 1/B - 1/A ∧ 1/B - 1/A ≤ 1/B := by
  have hp := lt_of_lt_of_le hb ha
  exact ⟨sub_nonneg.mpr (one_div_le_one_div_of_le hb ha),
    sub_le_self _ (by positivity)⟩

theorem kBound (a s d : ℝ) (ha : 0 < a) (hs : 0 < s)
    (hi : d^2 * a ≤ Real.pi * (a^3*s) * ((10/7)*s)) :
    d ≤ 15/7 * (a*s) := by
  have hu : Real.pi < 22/7 := by linarith [Real.pi_lt_d4]
  have hh : d^2 ≤ (15/7*(a*s))^2 := by
    apply le_of_mul_le_mul_right _ ha
    have h1 := mul_le_mul_of_nonneg_right hu.le
      (show 0 ≤ (a^3*s)*((10/7)*s) by positivity)
    nlinarith only [hi,h1,show 0 ≤ a^3*s^2 by positivity]
  by_contra! bad
  have ho : 0 < d - 15/7*(a*s) := by linarith
  nlinarith only [hh,mul_pos ho (show 0 < d + 15/7*(a*s) by linarith [show 0 < 15/7*(a*s) by positivity])]

theorem closeBound (q s a d wall : ℝ) (ha : 0 < a) (hs : 1 ≤ s)
    (hw : wall ≤ a*s)
    (hi : d^2 * a ≤ Real.pi * (a^3*s) * ((10/7)*s))
    (hb : q*s^2 ≤ 2*d+wall+(Real.pi/2)*a*s) :
    q*s ≤ 7*a := by
  have sp : 0 < s := by linarith
  have hp := mul_le_mul_of_nonneg_right Real.pi_lt_d4.le
    (show 0 ≤ a*s by positivity)
  apply le_of_mul_le_mul_right _ sp
  nlinarith only [hp, kBound a s d ha sp hi,hw,hb, mul_pos ha sp]

theorem cubicBound (q a s : ℝ) (hq : 0 ≤ q) (_ha : 0 < a) (hs : 0 < s)
    (h : q*s ≤ 7*a) :
    (q^2)^3 * (s^2)^4 ≤ 49^3 * (a^3*s)^2 := by
  have h1 := pow_le_pow_left₀ (mul_nonneg hq hs.le) h 6
  have h2 := mul_le_mul_of_nonneg_right h1 (sq_nonneg s)
  linarith only [h2]

theorem strictRatio (Y R L e : ℝ) (_hy : 0 ≤ Y) (hr : 0 < R) (hl : 0 < L)
    (he : 0 < e) (ht : Y^3*L^4 ≤ 49^3*R^3)
    (hlarge : 49^3 < e^3*L^4) : Y < e*R := by
  by_contra! h
  have h₁ := pow_le_pow_left₀ (mul_pos he hr).le h 3
  have h₂ := mul_le_mul_of_nonneg_right h₁ (by positivity : 0 ≤ L^4)
  have h₃ := mul_lt_mul_of_pos_right hlarge (by positivity : 0 < R^3)
  linarith only [h₂,h₃,ht]

theorem residual (flux diff adv observed : ℝ)
    (hp : 0 < flux) (hd : diff ≤ flux/4) (ha : adv ≤ flux/16)
    (hb : flux = diff + adv + observed) : flux/2 ≤ observed := by
  linarith

#print axioms prim_dz
#print axioms prim_db
#print axioms primitiveFactor
#print axioms advectivePrimitive
#print axioms beta_dz
#print axioms cancellation
#print axioms kernel
#print axioms kBound
#print axioms residual
#print axioms closeBound
#print axioms cubicBound
#print axioms strictRatio
end WallAudit
