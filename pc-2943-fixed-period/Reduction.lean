import Mathlib.Algebra.Module.LinearMap.Basic
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Tactic.Abel
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.GCongr

/- Supplementary algebra for the fixed-period proof. -/
namespace FixedPeriod

variable {X Y : Type*} [AddCommGroup X] [Module ℝ X] [AddCommGroup Y] [Module ℝ Y]

/-- Rectangular blocks, with r = V (1-D)⁻¹. -/
theorem fast_elimination (U : X →ₗ[ℝ] X) (V : Y →ₗ[ℝ] X) (W : X →ₗ[ℝ] Y)
    (D : Y →ₗ[ℝ] Y) (r : Y →ₗ[ℝ] X)
    (hr : ∀ v, r v - r (D v) = V v) (u : X) (v : Y) :
    U u + V v + r (W u + D v) - (u + r v) = U u - u + r (W u) := by
  rw [map_add, ← hr v]
  abel

/-- The residual is exactly along the scalar row. -/
theorem energy_elimination (b l : X →ₗ[ℝ] ℝ) (A : X →ₗ[ℝ] X)
    (e : X) (he : l e = 1)
    (hz : ∀ y, l y = 0 → b (A y) = 0) (x : X) :
    b (A x) = b (A e) * l x := by
  have h : l (x - (l x) • e) = 0 := by
    rw [map_sub, map_smul, smul_eq_mul, he, mul_one, sub_self]
  have r := hz _ h
  rw [map_sub, map_smul, map_sub, map_smul, smul_eq_mul] at r
  linarith

/-- Division-free form of the dispersion integral identity, a = m²+2K. -/
theorem dispersion (a K x : ℝ) :
    4 * (K^2 * (1 - x^2)) =
    (a + 2*K*x) * (a - 2*K*x) - (a^2 - 4*K^2) := by ring

theorem dispersion_positive (a K r : ℝ) (ha : 0 < a) (hK : 0 < K)
    (h : r^2 = a^2 - 4*K^2) : 0 < (a - r)/4 := by
  have hlt : r < a := by
    by_contra! w
    have hs : 0 ≤ (r-a)*(r+a) := mul_nonneg (by linarith) (by linarith)
    nlinarith [mul_pos hK hK]
  linarith

/-- Sum a scalar one-step estimate against a contracting geometric tail. -/
theorem summation (e : ℕ → ℝ) (C R q : ℝ)
    (hq : q < 1)
    (h : ∀ j, e (j+1) ≤ e j + R + C * q^j) (n : ℕ) :
    (1-q)*(e n - e 0 - n*R) ≤ C*(1-q^n) := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [Nat.cast_succ, pow_succ]
    have h1 := mul_le_mul_of_nonneg_left (h n) (show 0 ≤ 1-q by linarith)
    linarith only [ih,h1]

end FixedPeriod
