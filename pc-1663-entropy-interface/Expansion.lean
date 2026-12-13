import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity

namespace Expansion

noncomputable def speed (x : ℝ) : ℝ := 1 / (1 + Real.exp x)
noncomputable def tail (x : ℝ) : ℝ := Real.log (1 + Real.exp (-x))
noncomputable def pressure (x : ℝ) : ℝ := tail x - speed x

theorem speed_range (x : ℝ) : 0 < speed x ∧ speed x < 1 := by
  unfold speed
  have h := Real.exp_pos x
  exact ⟨by positivity, (div_lt_one (by positivity)).mpr (by linarith)⟩

theorem speed_slope (x : ℝ) :
    HasDerivAt speed (-speed x * (1-speed x)) x := by
  have h := Real.exp_pos x
  have a := (Real.hasDerivAt_exp x).const_add 1
  have e : HasDerivAt speed (-(Real.exp x) / (1+Real.exp x)^2) x := by
    have hfun : speed = (fun y : ℝ => 1 + Real.exp y)⁻¹ := by
      funext y
      exact one_div _
    rw [hfun]
    exact a.inv (by positivity)
  have eq : -(Real.exp x) / (1+Real.exp x)^2 = -speed x * (1-speed x) := by
    unfold speed
    field_simp
    ring
  rw [← eq]
  exact e

theorem tail_slope (x : ℝ) : HasDerivAt tail (-speed x) x := by
  have h := Real.exp_pos x
  have h' := Real.exp_pos (-x)
  have d := (((hasDerivAt_id' x).neg.exp).const_add 1).log (by positivity)
  have eq : Real.exp (-x) * (-1) / (1+Real.exp (-x)) = -speed x := by
    unfold speed
    rw [Real.exp_neg]
    field_simp
    ring
  rw [← eq]
  exact d

theorem pressure_slope (x : ℝ) :
    HasDerivAt pressure (-(speed x)^2) x := by
  have e : -(speed x)^2 = -speed x - (-speed x * (1-speed x)) := by ring
  rw [e]
  exact (tail_slope x).sub (speed_slope x)

theorem pressure_second (x : ℝ) :
    HasDerivAt (fun y => -(speed y)^2) (2*(speed x)^2*(1-speed x)) x := by
  have h := ((speed_slope x).pow 2).neg
  convert h using 1
  simp
  ring

theorem pressure_strict (x : ℝ) : 0 < 2*(speed x)^2*(1-speed x) := by
  have hx := (speed_range x).1
  have hy := sub_pos.mpr (speed_range x).2
  positivity

theorem fan_transport (xi c v u : ℝ) (hp : u = -xi*v)
    (hs : c^2 = xi^2) : -xi*v-u=0 ∧ -xi*u-c^2*v=0 := by
  rw [hp,hs]
  constructor <;> ring

theorem pencil (l d k b : ℝ) :
    l * (l * (l-k)) - (d*(l-k) + b*b) =
    (l^2-d)*(l-k)-b^2 := by ring

theorem flux_cone (a b c D : ℝ) (hd : a^2+b^2+c^2 ≤ 8*D) :
    |(-a*b+c^2/2)| ≤ 4*D := by
  rw [abs_le]
  constructor
  · nlinarith [sq_nonneg (a-b), sq_nonneg c]
  · nlinarith [sq_nonneg (a+b)]

theorem transverse_fan (ux p P base slope v : ℝ) (hs : 0 ≤ ux)
    (hp : base+slope*v ≤ p) (hP : p ≤ P) :
    -ux * (P-base-slope*v) ≤ 0 := by
  exact mul_nonpos_of_nonpos_of_nonneg (by linarith) (by linarith)

theorem center (ut du ux p pL A t : ℝ)
    (hx : 0 ≤ ux) (hp : pL ≤ p) (ht : |ut| ≤ t) (hu : |du| ≤ A) :
    -ut*du - ux*(p-pL) ≤ t*A := by
  have h : |-ut*du| ≤ t*A := by
    rw [abs_mul,abs_neg]
    exact mul_le_mul ht hu (abs_nonneg _) (le_trans (abs_nonneg _) ht)
  linarith [le_abs_self (-ut*du),mul_nonneg hx (sub_nonneg.mpr hp)]

theorem band_exclusion (m length t initial rate cost : ℝ)
    (ht : 0 < t) (hcost : cost < m*length/2)
    (hinit : initial < t*(m*length/2))
    (hband : t*(m*length) ≤ rate)
    (hcone : rate ≤ initial + t*cost) : False := by
  linarith [mul_lt_mul_of_pos_left hcost ht]

theorem atom_balance (a h : ℝ) :
    2*(a-h) - ((a-h) - (-(a-h))) = 0 := by ring

end Expansion

namespace Side

-- Coordinate swap with the shear r=t-1-3x.
theorem shear (W f pt px : ℝ) :
    (3*W+f)*pt + W*(px-3*pt) = W*px+f*pt := by ring

theorem determinant (b j a z : ℝ) (hb : -1 ≤ b) (hj : j^2 ≤ 1)
    (ha : 0 < a) (ha1 : a ≤ 1) (hz : 0 < z) (hz1 : z ≤ 1) :
    5 ≤ 3*(3+b)-j^2*a*z := by
  have h := mul_le_mul hj ha1 ha.le (by norm_num)
  have e := mul_le_mul h hz1 hz.le (by norm_num)
  linarith only [hb,e]

theorem distinct (b j a z : ℝ) (hc : b^2+j^2=1) (ha : 0 < a) (hz : 0 < z) :
    0 < b^2+4*j^2*a*z := by
  by_cases he : j = 0
  · rw [he] at hc ⊢
    linarith
  · have hh := sq_pos_of_ne_zero he
    positivity

theorem entropy_gradient (b j a z p f dv du : ℝ) :
    (3+b)*(-p)*dv + 3*f*du + j*((-a)*f*dv+p*z*du) =
    (-p)*((3+b)*dv-j*z*du) + f*(3*du-j*a*dv) := by ring

theorem fixed_state_y (db dj v p f e dv du b j a z y : ℝ)
    (hv : (3+b)*dv-j*z*du + db*v-dj*f = 0)
    (hu : 3*du-j*a*dv+dj*p = 0) :
    (3+b)*(-p)*dv + 3*f*du + j*((-a)*f*dv+p*z*du) +
      db*e+dj*p*f+10000*y = db*(e+v*p)-dj*p*f+10000*y := by
  rw [entropy_gradient]
  linarith only [congrArg (fun x : ℝ => -p*x) hv,
    congrArg (fun x : ℝ => f*x) hu]

theorem schur (A C P F J : ℝ) (hA : |A| ≤ 3) (hC : |C| ≤ 3)
    (hP : |P| ≤ 36) (hF : |F| ≤ 35) (hJ : |J| ≤ 612) :
    0 < 10000+A*J-C*P*F := by
  have aa : |A*J| ≤ 3*612 := by
    rw [abs_mul]
    exact mul_le_mul hA hJ (abs_nonneg _) (by norm_num)
  have bb : |C*P*F| ≤ 3*36*35 := by
    rw [abs_mul,abs_mul]
    exact mul_le_mul (mul_le_mul hC hP (abs_nonneg _) (by norm_num)) hF
      (abs_nonneg _) (by norm_num)
  linarith [(abs_le.mp aa).1,(abs_le.mp bb).2]

theorem dual_cone (a b D : ℝ) (h : a^2+b^2 ≤ 2*D) :
    |-a*b| ≤ D := by
  rw [abs_le]
  constructor
  · nlinarith [sq_nonneg (a-b)]
  · nlinarith [sq_nonneg (a+b)]

theorem singular_coefficient (h i v g : ℝ) (hg : 0 ≤ g)
    (h1 : h ≤ 2*v/32) (h2 : i ≤ g/31) :
    h+i ≤ (v+g)/16 := by linarith

theorem forcing_zero (I C : ℝ) (hi : 0 ≤ I) (hc : 0 < C)
    (h : ∀ eps : ℝ, 0 < eps → I ≤ C*eps) : I = 0 := by
  by_contra he
  have hp := lt_of_le_of_ne hi (Ne.symm he)
  have a := h (I/(2*C)) (by positivity)
  have ee : C*(I/(2*C)) = I/2 := by field_simp
  linarith

end Side
