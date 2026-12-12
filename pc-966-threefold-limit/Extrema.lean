import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp

/- Selected analytic implications. The layer identities, the derivative formulas,
   the validated integral bounds and the Euler problem are outside this file. -/
open Set Filter Topology
namespace Threefold

/-- An interior zero of the derivative with positive second derivative
cannot realize the maximum. -/
theorem edgeMax (F f : ℝ → ℝ) (a b : ℝ) (hab : a < b)
    (hc : ContinuousOn F (Icc a b))
    (hd : ∀ x ∈ Ioo a b, HasDerivAt F (f x) x)
    (hp : ∀ x ∈ Ioo a b, f x = 0 → ∃ k > 0, HasDerivAt f k x)
    (u : ℝ) (hu : u ∈ Icc a b) : F u ≤ max (F a) (F b) := by
  obtain ⟨x, hx, hm⟩ := isCompact_Icc.exists_isMaxOn (nonempty_Icc.mpr hab.le) hc
  rcases hx.1.eq_or_lt with h | ha
  · exact le_max_of_le_left (h ▸ hm hu : F u ≤ F a)
  rcases hx.2.eq_or_lt with h | hb
  · exact le_max_of_le_right (h ▸ hm hu : F u ≤ F b)
  have hz := (hm.isLocalMax (Icc_mem_nhds ha hb)).hasDerivAt_eq_zero (hd x ⟨ha,hb⟩)
  obtain ⟨k,hk,hfk⟩ := hp x ⟨ha,hb⟩ hz
  have he : ∀ᶠ t in 𝓝[>] (0 : ℝ), 0 < t⁻¹ • (f (x+t) - f x) :=
    hfk.tendsto_slope_zero_right.eventually (lt_mem_nhds hk)
  obtain ⟨e,he0,hed⟩ := (nhdsGT_basis (0:ℝ)).mem_iff.mp he
  let y := min (x+e) b
  have hy : x < y := lt_min (by linarith) hb
  have hyb : y ≤ b := min_le_right _ _
  have hye : y ≤ x+e := min_le_left _ _
  have hsub : Icc x y ⊆ Icc a b := fun _ h => ⟨ha.le.trans h.1,h.2.trans hyb⟩
  obtain ⟨c,hc',hs⟩ := exists_hasDerivAt_eq_slope F f hy (hc.mono hsub)
    (fun z h => hd z ⟨ha.trans h.1,h.2.trans_le hyb⟩)
  have hcx := sub_pos.mpr hc'.1
  have hce : c-x < e := by linarith [hc'.2]
  have hsl : 0 < (c-x)⁻¹ • (f (x+(c-x)) - f x) := hed ⟨hcx,hce⟩
  rw [smul_eq_mul, show x+(c-x) = c by ring, hz, sub_zero] at hsl
  have hneg : f c ≤ 0 := hs ▸ div_nonpos_of_nonpos_of_nonneg
    (sub_nonpos.mpr (hm (hsub (right_mem_Icc.mpr hy.le)))) (sub_nonneg.mpr hy.le)
  exact False.elim ((not_lt_of_ge (mul_nonpos_of_nonneg_of_nonpos
    (inv_nonneg.mpr hcx.le) hneg)) hsl)

theorem angularIdentity (A C Y : ℝ) :
    A*(C^2-1+A^2+Y^2-2*C*A*Y)+(Y-C*A)*(C-A*Y) = (1-A^2)*(C*Y-A) := by
  ring

/-- l = sqrt(B), n = S-Y, b = A B/L, R = Y-C A.
The premise is the first derivative equation for 2 pi G. -/
theorem curvature (l n R t b : ℝ) (hl : 0 < l) (hn : 0 < n)
    (hr : -l < R) (ht : 0 ≤ t) (hb : 0 ≤ b+R)
    (hz : Real.log (n/l) + t = 0) :
    0 < l^2/n + R + t*(b+2*R) := by
  have hlog : Real.log (l/n) = t := by
    rw [Real.log_div hl.ne' hn.ne']
    rw [Real.log_div hn.ne' hl.ne'] at hz
    linarith
  have hx : Real.exp t = l/n := by
    rw [← hlog,Real.exp_log (div_pos hl hn)]
  have h := Real.add_one_le_exp t
  rw [hx] at h
  have h' := mul_le_mul_of_nonneg_left h hl.le
  rw [show l*(l/n) = l^2/n by ring] at h'
  nlinarith [mul_pos (show 0 < l+R by linarith) (show 0 < t+1 by linarith),
             mul_nonneg ht hb]

theorem combine (q low upper w e h δ : ℝ) (hw : 0 ≤ w) (he : 0 ≤ e)
    (hs : (1:ℝ)/3 ≤ q) (hl : low ≤ q+e*w)
    (hg : q-h*w ≤ upper) (hc : upper+δ ≤ max ((1:ℝ)/3) low) :
    δ ≤ (h+e)*w := by
  have bound : max ((1:ℝ)/3) low ≤ q+e*w :=
    max_le (by linarith [mul_nonneg he hw]) hl
  nlinarith

theorem deficit (C A Y p : ℝ) :
    p*(C-A*Y) - (C^2-1+A^2+Y^2-2*C*A*Y) =
      (1-A^2)*(p*C-p^2) + A^2*(C-1)*(p-(C-1)) +
      (Y-A)*(A*(2*C-p-1)-Y) + (1-A^2)*(p^2-C^2+1) := by
  ring

end Threefold
