import Mathlib.Basic.Real.Basic
import Mathlib.LinearAlgebra.Matrix.Kronecker
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

namespace QutritCost

def delta (i j : Fin 3) : ℤ := if i = j then 1 else 0

/-- Twice the local Kraus product, in component form. -/
def twiceProduct (i j a b : Fin 3) : ℤ :=
  delta i j * delta a b - delta a j * delta b i

def inverseMap (m : Fin 3 → Fin 3 → ℤ) (a b : Fin 3) : ℤ :=
  (m 0 0 + m 1 1 + m 2 2) * delta a b - 2 * m b a

theorem recoverMatrixUnit (i j a b : Fin 3) :
    inverseMap (twiceProduct i j) a b = 2 * delta a i * delta b j := by
  fin_cases i <;> fin_cases j <;> fin_cases a <;> fin_cases b <;> decide

abbrev PairIndex := Fin 3 × Fin 3

/-- Coordinates of A_i* A_j and of its inverse as superoperators. -/
def productCoordinates : Matrix PairIndex PairIndex ℚ := fun ab ij =>
  (twiceProduct ij.1 ij.2 ab.1 ab.2 : ℚ) / 2

def recoveryCoordinates : Matrix PairIndex PairIndex ℚ := fun ij ab =>
  (delta ij.1 ij.2 * delta ab.1 ab.2 - 2 * delta ij.1 ab.2 * delta ij.2 ab.1 : ℤ)

theorem localLeftInverse : recoveryCoordinates * productCoordinates = 1 := by
  ext ⟨i,j⟩ ⟨a,b⟩
  simp only [Matrix.mul_apply, Fintype.sum_prod_type, Fin.sum_univ_three]
  fin_cases i <;> fin_cases j <;> fin_cases a <;> fin_cases b <;>
    norm_num [recoveryCoordinates, productCoordinates, twiceProduct, delta, Matrix.one_apply]

def Indices : ℕ → Type
  | 0 => Fin 1
  | n+1 => PairIndex × Indices n

instance indicesFinite : (n : ℕ) → Fintype (Indices n)
  | 0 => inferInstanceAs (Fintype (Fin 1))
  | n+1 => by
      letI := indicesFinite n
      exact inferInstanceAs (Fintype (PairIndex × Indices n))

instance indicesDecidable : (n : ℕ) → DecidableEq (Indices n)
  | 0 => inferInstanceAs (DecidableEq (Fin 1))
  | n+1 => by
      letI := indicesDecidable n
      exact inferInstanceAs (DecidableEq (PairIndex × Indices n))

def tensorPower (m : Matrix PairIndex PairIndex ℚ) :
    (n : ℕ) → Matrix (Indices n) (Indices n) ℚ
  | 0 => (1 : Matrix (Fin 1) (Fin 1) ℚ)
  | n+1 => Matrix.kronecker m (tensorPower m n)

theorem tensorLeftInverse (n : ℕ) :
    tensorPower recoveryCoordinates n * tensorPower productCoordinates n = 1 := by
  induction n with
  | zero => exact Matrix.one_mul _
  | succ n ih =>
    change Matrix.kronecker recoveryCoordinates (tensorPower recoveryCoordinates n) *
      Matrix.kronecker productCoordinates (tensorPower productCoordinates n) =
      (1 : Matrix (PairIndex × Indices n) (PairIndex × Indices n) ℚ)
    exact (Matrix.mul_kronecker_mul recoveryCoordinates productCoordinates
      (tensorPower recoveryCoordinates n) (tensorPower productCoordinates n)).symm.trans
      (by rw [localLeftInverse, ih]; exact Matrix.one_kronecker_one)

/-- Each column may be a separate bath matrix entry. The result holds over any
coefficient semiring equipped with a ring homomorphism from the rationals. -/
theorem recoverEnvironmentColumns {R J : Type*} [Semiring R] (f : ℚ →+* R) (n : ℕ)
    (x : Matrix (Indices n) J R) :
    f.mapMatrix (tensorPower recoveryCoordinates n) *
      (f.mapMatrix (tensorPower productCoordinates n) * x) = x := by
  rw [← Matrix.mul_assoc, ← map_mul, tensorLeftInverse, map_one, Matrix.one_mul]

/-- Extract the half-rank work bound from a Gram defect and an error budget.
Here k is the induced norm bound, x bounds the reconstruction error amplitude. -/
theorem halfRank (d q k x e : ℝ) (hd : 0 ≤ d) (hk : 0 ≤ k) (hx : 0 ≤ x)
    (herr : x^2 ≤ 2 * e) (budget : 8 * k^2 * e ≤ 1)
    (ratio : d * (1 - k*x) ≤ q) : d/2 ≤ q := by
  have hh := mul_le_mul_of_nonneg_left herr (sq_nonneg k)
  have hkx : 0 ≤ k*x := mul_nonneg hk hx
  have hprod : k*x ≤ 1/2 := by
    by_contra! h
    have hp : 0 < (k*x-1/2) * (k*x+1/2) :=
      mul_pos (by linarith) (by linarith)
    nlinarith [hh]
  nlinarith [mul_nonneg hd (sub_nonneg.mpr hprod)]

end QutritCost

#print axioms QutritCost.recoverMatrixUnit
#print axioms QutritCost.localLeftInverse
#print axioms QutritCost.tensorLeftInverse
#print axioms QutritCost.recoverEnvironmentColumns
#print axioms QutritCost.halfRank
