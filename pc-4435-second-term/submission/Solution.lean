import Mathlib.Algebra.Order.Field.Basic
import Mathlib.Tactic.Linarith

/- Arithmetic lemmas for the power gains in the partial result.
   This file does not prove the registered all-exponents statement. -/
namespace SphereTransfer
variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]

theorem gains (a e : K) (_ha : 0 < a) (_hb : a < 4/5) (he : 0 < e)
    (h1 : e ≤ (4/5-a)/2) (h2 : e ≤ a*(1-a)/80) :
    let q := 5*(a+e)/4
    let t := a/40
    q < 1 ∧ q < 2*a ∧ q < a+1/2 ∧
    e ≤ t*(1-a) ∧ a*t+e ≤ 2*q/5 ∧ (1+a)*t+e ≤ 1/5 := by
  dsimp
  have he' : e ≤ a/80 := by nlinarith [mul_pos _ha _ha]
  have has : a*a < a := by nlinarith [mul_pos _ha (show 0 < 1-a by linarith)]
  exact ⟨by linarith, by linarith, by linarith, by nlinarith, by nlinarith, by nlinarith⟩

theorem iteration (a q g h : K) (hg : g ≤ q) (hq : q < 1)
    (_ha : q < 2*a) (hstep : h ≤ (a-q/2)/2) (hcap : h ≤ (1-q)/2) :
    g+h < 1 ∧ g+h < a+g/2 := by
  constructor <;> linarith

theorem scale (a e : K) : (4/5)*(5*(a+e)/4) = a+e := by linarith

end SphereTransfer
