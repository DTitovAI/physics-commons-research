import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.LinearCombination

/- Supplementary finite inequalities from the ancient Landau argument. -/
namespace AncientBounds

theorem truncatedEntropy (diag error cross density h : ℝ)
    (hc : cross = h^2) (h1 : 0 ≤ h) (h2 : h ≤ density)
    (he : 0 ≤ error) (h3 : density - h ≤ error) :
    diag - cross ≤ (diag - h * density) + error * density := by
  nlinarith [mul_le_mul_of_nonneg_left h3 h1, mul_le_mul_of_nonneg_left h2 he]

theorem radialSign (k r p : ℝ) (hr : 0 < r) (hk : 0 ≤ k) (hp : 0 ≤ p) :
    2 * k / r * (p / r) + 2 * (-2 * k / r^2) * p =
    -2*k*p/r^2 ∧ -2*k*p/r^2 ≤ 0 := by
  constructor
  · field_simp
    ring
  · exact div_nonpos_of_nonpos_of_nonneg (by nlinarith [mul_nonneg hk hp]) (sq_nonneg r)

theorem absorb (s d b c : ℝ) (hs : 0 ≤ s) (hd : 0 ≤ d) (hb : 0 ≤ b)
    (h : s ≤ b + c) (h2 : b^2 ≤ d*s) : s ≤ d+2*c := by
  by_cases hzero : s = 0
  · have : b = 0 := by nlinarith [sq_nonneg b]
    linarith
  have pos : 0 < s := lt_of_le_of_ne hs (Ne.symm hzero)
  have bound : (2*b-s-d)*s ≤ 0 := by nlinarith [sq_nonneg (s-b)]
  have : 2*b-s-d ≤ 0 := le_of_mul_le_mul_right (by simpa using bound : (2*b-s-d)*s ≤ 0*s) pos
  linarith

theorem iterationBudget :
    (5:ℚ)+6/100-7 < 0 ∧
    (98:ℚ)/100 < 1 - 1/100 ∧
    (162:ℚ)/100 < 1 + 2*(98/100)/3 - 2/100 ∧
    (205:ℚ)/100 < 1 + 2*(162/100)/3 - 2/100 ∧
    (205:ℚ)/100 < 2 + 1/10 - 2/100 ∧
    (205:ℚ)/100 < 9/2 - 2 - 2/100 ∧
    (205:ℚ)/100 < 2*(162/100) := by norm_num

theorem entropyGap (a b m u : ℝ) (hb : 0 ≤ b)
    (hm : 0 ≤ m) (hlog : 1/2 ≤ u)
    (hupper : a ≤ b) (h : 3*u*m ≤ (9/40+1/4)*a) :
    2*m ≤ b := by
  nlinarith [mul_le_mul_of_nonneg_right hlog hm]

theorem skipEmpty (past reached current err : ℝ)
    (full : 2*past ≤ reached) (gap : reached ≤ current+err)
    (small : err ≤ past/2) : (3/2)*past ≤ current := by linarith

theorem squareGrowth (m : ℕ → ℝ) (n₀ : ℕ)
    (h : ∀ n : ℕ, n₀ ≤ n → (3/2)*m (n^2) ≤ m ((n+1)^2)) (j : ℕ) :
    (3/2)^j*m (n₀^2) ≤ m ((n₀+j)^2) := by
  induction j with
  | zero => simp
  | succ k ih =>
    have step := h (n₀+k) (Nat.le_add_right n₀ k)
    calc
      (3/2)^(k+1)*m (n₀^2) = (3/2)*((3/2)^k*m (n₀^2)) := by ring
      _ ≤ (3/2)*m ((n₀+k)^2) := mul_le_mul_of_nonneg_left ih (by norm_num)
      _ ≤ m ((n₀+(k+1))^2) := by simpa [Nat.add_assoc] using step

end AncientBounds
namespace LocalCoulomb

-- The two endpoints of the weight split in rigidity (3).
theorem splitGradient (a b x y : ℝ) (h : a+b ≠ 0) :
    2*(a*x-b*y)/(a+b) + ((b-a)/(a+b))*(x+y) = x-y := by
  field_simp
  ring

-- The numerical angular margin with a slightly weakened constant 7/10.
theorem angularSlack (t p s : ℝ) (h : t^2+(19/4)*p^2 ≤ s) :
    3*p*t ≤ (7/10)*s := by
  nlinarith [sq_nonneg (t-15/7*p), sq_nonneg p]

-- After moving the first second derivative onto g W g and integrating
-- the q' term by parts, the other first-derivative terms cancel.
theorem weightedVariation (q g w dw ddw p : ℝ) :
    (2*q^2*w+4*g*dw*q+g^2*ddw) + 4*p*g*w*q
      - 4*(q^2*w+g*dw*q+p*g*w*q) = -2*w*q^2+g^2*ddw := by ring

-- The scalar Fisher derivative after subtracting propagation of the test.
theorem derivativeCancellation (f df ddf u du ddu : ℝ) :
    2*u*(f*ddu+2*df*du+ddf*u)-u^2*ddf =
      (f*(2*du^2+2*u*ddu)+4*df*u*du+ddf*u^2)-2*f*du^2 := by ring

theorem weightExponents :
    -(5:ℚ)+1+7/2 < 0 ∧
    (3:ℚ)-4 = -1 ∧
    -(3:ℚ)+1 < 0 ∧
    (1:ℚ)/2 < 3/4 ∧ (3:ℚ)/4 < 1 ∧ (7:ℚ)/10 < 1 := by norm_num

theorem hardyPowers (m k alpha : ℝ) (h : 1 ≤ m*alpha)
    (h2 : 2*m+6 ≤ k) :
    k ≤ k-1+m*alpha ∧ 0 ≤ k-1-2*m := by constructor <;> linarith

theorem absorbHessian (loss H fourth a b c e : ℝ)
    (hb : 0 ≤ b) (hH : 0 ≤ H)
    (h1 : loss ≤ -a*H+b*(H+fourth)+e)
    (h2 : fourth ≤ c*H+e)
    (h3 : b*(1+c) ≤ a) :
    loss ≤ (1+b)*e := by
  nlinarith [mul_le_mul_of_nonneg_left h2 hb, mul_le_mul_of_nonneg_right h3 hH]

theorem beforeDoubling (a previous increment limit : ℝ)
    (ha : 0 < a) (hp : previous ≤ 3*a/2) (hi : increment ≤ a/4)
    (ht : 2*a ≤ limit) : previous+increment < limit := by linarith

end LocalCoulomb
