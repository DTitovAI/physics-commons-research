import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.NormNum

/-!
Scalar and recurrence audit of the short-step manuscript. The tracker,
entropy theory, localization, and passage to the limit are not formalized.
-/
namespace SignedIntervalAudit

def jp (x y l d : ℝ) := max y 0 * d - max x 0 * l
def jn (x y l d : ℝ) := max (-y) 0 * d - max (-x) 0 * l

def FrontCost (x y l d A R E : ℝ) : Prop :=
  jp x y l d ≤ |y*d-x*l| + A*E ∧
  jn x y l d ≤ |y*d-x*l| + A*E ∧
  |x*l| + |y*d| ≤ x*l + y*d + 2*(|jp x y l d| + |jn x y l d|) + 4*R*E

lemma lowerProd (x l R E : ℝ) (hx : 0 ≤ x) (hR : x ≤ R)
    (he : 0 ≤ E) (hl : -E ≤ l) : -(R*E) ≤ x*l := by
  have h := mul_le_mul_of_nonneg_left hl hx
  have h' := mul_le_mul_of_nonneg_right hR he
  nlinarith

lemma wrongWay (a b T : ℝ) (ht : 0 ≤ T) (ha : -T ≤ a) (hb : -T ≤ b) :
    |a| + |b| ≤ a+b+4*T := by
  have aa : |a| ≤ a+2*T := abs_le.mpr ⟨by linarith, by linarith⟩
  have bb : |b| ≤ b+2*T := abs_le.mpr ⟨by linarith, by linarith⟩
  linarith

lemma equalPos (x y l d A R E : ℝ)
    (hA : 0 ≤ A) (hR : 0 ≤ R) (he : 0 ≤ E)
    (hx : 0 ≤ x) (hy : 0 ≤ y) (hX : x ≤ R) (hY : y ≤ R)
    (hl : -E ≤ l) (hd : -E ≤ d) : FrontCost x y l d A R E := by
  unfold FrontCost jp jn
  rw [max_eq_left hx, max_eq_left hy, max_eq_right (neg_nonpos.mpr hx),
     max_eq_right (neg_nonpos.mpr hy)]
  have h := wrongWay _ _ _ (mul_nonneg hR he) (lowerProd _ _ _ _ hx hX he hl)
    (lowerProd _ _ _ _ hy hY he hd)
  have ha := mul_nonneg hA he
  have hp := abs_nonneg (y*d-x*l)
  refine ⟨by linarith [le_abs_self (y*d-x*l)], by linarith, ?_⟩
  linarith [abs_nonneg (0*d-0*l)]

lemma equalNeg (x y l d A R E : ℝ)
    (hA : 0 ≤ A) (hR : 0 ≤ R) (he : 0 ≤ E)
    (hx : x ≤ 0) (hy : y ≤ 0) (hX : -x ≤ R) (hY : -y ≤ R)
    (hl : l ≤ E) (hd : d ≤ E) : FrontCost x y l d A R E := by
  unfold FrontCost jp jn
  rw [max_eq_right hx, max_eq_right hy, max_eq_left (neg_nonneg.mpr hx),
      max_eq_left (neg_nonneg.mpr hy)]
  have h1 := lowerProd (-x) (-l) R E (neg_nonneg.mpr hx) hX he (by linarith)
  have h2 := lowerProd (-y) (-d) R E (neg_nonneg.mpr hy) hY he (by linarith)
  rw [neg_mul_neg] at h1 h2
  have h := wrongWay _ _ _ (mul_nonneg hR he) h1 h2
  have ha := mul_nonneg hA he
  have hp := abs_nonneg (y*d-x*l)
  refine ⟨by linarith, by linarith [neg_le_abs (y*d-x*l)], ?_⟩
  linarith [abs_nonneg (0*d-0*l), abs_nonneg (-y*d- -x*l)]

lemma changed (x y l d A R E : ℝ) (hR : 0 ≤ R) (he : 0 ≤ E)
    (hc : (x ≤ 0 ∧ 0 ≤ y) ∨ (0 ≤ x ∧ y ≤ 0)) (ha : |y-x| ≤ A)
    (hl : -E ≤ l) (hd : d ≤ E) : FrontCost x y l d A R E := by
  have h1 := (abs_le.mp ha).1
  have h2 := (abs_le.mp ha).2
  have h3 := mul_nonneg hR he
  have hp := abs_nonneg (y*d-x*l)
  have hn := neg_le_abs (x*l)
  have hn' := neg_le_abs (y*d)
  unfold FrontCost jp jn
  rcases hc with ⟨hx,hy⟩|⟨hx,hy⟩
  · rw [max_eq_right hx, max_eq_left hy, max_eq_left (neg_nonneg.mpr hx),
      max_eq_right (neg_nonpos.mpr hy)]
    have p := lowerProd y (-d) A E hy (by linarith) he (by linarith)
    have n := lowerProd (-x) l A E (neg_nonneg.mpr hx) (by linarith) he hl
    refine ⟨by linarith, by linarith, ?_⟩
    simp only [zero_mul, sub_zero, zero_sub, neg_mul, abs_neg]
    linarith
  · rw [max_eq_left hx, max_eq_right hy, max_eq_right (neg_nonpos.mpr hx),
      max_eq_left (neg_nonneg.mpr hy)]
    have p := lowerProd x l A E hx (by linarith) he hl
    have n := lowerProd (-y) (-d) A E (neg_nonneg.mpr hy) (by linarith) he (by linarith)
    refine ⟨by linarith, by linarith, ?_⟩
    simp only [zero_mul, sub_zero, zero_sub, neg_mul, abs_neg]
    linarith

theorem orientedFront (x y l d A R c f e t : ℝ)
    (he : 0 ≤ e) (ht : 0 ≤ t) (hc : 0 ≤ c) (hf : 0 ≤ f)
    (hX : |x| ≤ R) (hY : |y| ≤ R) (ha : |y-x| ≤ A)
    (hor : x ≤ y + t) (hl : |l-c*y| ≤ e) (hd : |d-f*x| ≤ e) :
    FrontCost x y l d A R (e + (c+f)*t) := by
  have hR := le_trans (abs_nonneg x) hX
  have hA := le_trans (abs_nonneg (y-x)) ha
  have hE : 0 ≤ e + (c+f)*t := by positivity
  obtain ⟨L1,L2⟩ := abs_le.mp hl
  obtain ⟨D1,D2⟩ := abs_le.mp hd
  have ct := mul_nonneg hc ht
  have ft := mul_nonneg hf ht
  rcases le_total 0 x with hx|hx <;> rcases le_total 0 y with hy|hy
  · exact equalPos _ _ _ _ _ _ _ hA hR hE hx hy
      ((le_abs_self x).trans hX) ((le_abs_self y).trans hY)
      (by linarith [mul_nonneg hc hy]) (by linarith [mul_nonneg hf hx])
  · have yt : 0 ≤ y+t := by linarith
    have tx : 0 ≤ t-x := by linarith
    exact changed _ _ _ _ _ _ _ hR hE (.inr ⟨hx,hy⟩) ha
      (by nlinarith [mul_nonneg hc yt]) (by nlinarith [mul_nonneg hf tx])
  · exact changed _ _ _ _ _ _ _ hR hE (.inl ⟨hx,hy⟩) ha
      (by linarith [mul_nonneg hc hy]) (by linarith [mul_nonpos_of_nonneg_of_nonpos hf hx])
  · exact equalNeg _ _ _ _ _ _ _ hA hR hE hx hy
      ((neg_le_abs x).trans hX) ((neg_le_abs y).trans hY)
      (by linarith [mul_nonpos_of_nonneg_of_nonpos hc hy])
      (by linarith [mul_nonpos_of_nonneg_of_nonpos hf hx])

end SignedIntervalAudit

namespace SignedIntervalAudit

theorem weightedContribution (x y l d A R E w : ℝ) (hw : 0 ≤ w)
    (front : FrontCost x y l d A R E) :
    -w/2*(x*l+y*d) ≤ -w/2*(|x*l|+|y*d|)+
      w*(|jp x y l d|+|jn x y l d|)+2*w*R*E := by
  have H := mul_le_mul_of_nonneg_left front.2.2 hw
  linarith

theorem signLossRequired (a : ℝ) (ha : 0 < a) :
    (-a)*(a/2) + a*(-a/2) < |(-a)*(a/2)| + |a*(-a/2)| := by
  have H : (-a)*(a/2)+a*(-a/2) < 0 := by nlinarith [mul_pos ha ha]
  exact lt_of_lt_of_le H (add_nonneg (abs_nonneg _) (abs_nonneg _))

theorem signedCost (top low mid high base B j c t r : ℝ)
    (hj : 0 ≤ j) (hb : 0 ≤ B)
    (comb : top ≤ low+mid+high) (fine : high ≤ c*(B*j)) (coarse : low ≤ c*(B*j))
    (middle : mid ≤ base+(2*c+r)*(B*j))
    (old : base ≤ B*j) (small : 4*c+r ≤ t) :
    top ≤ ((1+t)*B)*j := by
  have H := mul_le_mul_of_nonneg_right small (mul_nonneg hb hj)
  linarith

theorem powAux (a : ℝ) (ha : 0 ≤ a) (k : ℕ) :
    (1-(k:ℝ)*a)*(1+a)^k ≤ 1 := by
  induction k with
  | zero => simp
  | succ k ih =>
    have H : (1-((k+1:ℕ):ℝ)*a)*(1+a) ≤ 1-(k:ℝ)*a := by
      rw [Nat.cast_add, Nat.cast_one]
      nlinarith [sq_nonneg a,mul_nonneg (Nat.cast_nonneg (α:=ℝ) k) (sq_nonneg a)]
    have step := (mul_le_mul_of_nonneg_right H
      (pow_nonneg (show 0 ≤ 1+a by linarith) k)).trans ih
    rw [pow_succ]
    calc
      _ = (1-((k+1:ℕ):ℝ)*a)*(1+a)*(1+a)^k := by ring
      _ ≤ 1 := step

theorem combinePieces (s : ℕ → ℝ) (n : ℕ) (a : ℝ)
    (hn : (n:ℝ)*a ≤ 1/5) (ha : 0 ≤ a) (hs : 0 ≤ s 0)
    (one : ∀ k < n, s (k+1) ≤ (1+a)*s k) : 4*s n ≤ 5*s 0 := by
  have bridge : ∀ k ≤ n, s k ≤ (1+a)^k * s 0 := by
    intro k
    induction k with
    | zero => intro _; simp
    | succ k ih =>
      intro hk
      have hv := ih (Nat.le_of_succ_le hk)
      have hm := mul_le_mul_of_nonneg_left hv (show 0 ≤ 1+a by linarith)
      exact (one k hk).trans (by rw [pow_succ']; linarith)
  have H := powAux a ha n
  have H1 := mul_le_mul_of_nonneg_right hn (pow_nonneg (show 0 ≤ 1+a by linarith) n)
  have H2 : 4*(1+a)^n ≤ 5 := by linarith
  linarith [bridge n le_rfl, mul_le_mul_of_nonneg_right H2 hs]

open Filter Topology

theorem conditionalUniqueness (p : ℕ → ℝ) (A a : ℝ) (n : ℕ)
    (hn : (n:ℝ)*a ≤ 1/5) (ha : 0 ≤ a)
    (hp : ∀ k, 0 ≤ p k)
    (bound : ∀ k, (p k)^2 ≤ (1/2:ℝ)^k*A)
    (evolve : ∀ k, ∃ s : ℕ → ℝ, s 0 = p (k+1) ∧ s n = p k ∧
       ∀ l < n, s (l+1) ≤ (1+a)*s l) :
    p 0 = 0 := by
  have step (k : ℕ) : 4*p k ≤ 5*p (k+1) := by
    obtain ⟨s,h0,h1,he⟩ := evolve k
    simpa only [h0,h1] using combinePieces s n a hn ha (h0.symm ▸ hp (k+1)) he
  have powB (k : ℕ) : (p 0)^2 ≤ (25/16:ℝ)^k * (p k)^2 := by
    induction k with
    | zero => simp
    | succ k ih =>
      have hh := pow_le_pow_left₀ (mul_nonneg (by norm_num : (0:ℝ) ≤ 4) (hp k)) (step k) 2
      have H : (p k)^2 ≤ 25/16 * (p (k+1))^2 := by nlinarith
      rw [pow_succ (25/16:ℝ) k, mul_assoc]
      exact ih.trans (mul_le_mul_of_nonneg_left H (by positivity))
  have dh (k : ℕ) : (p 0)^2 ≤ (25/32:ℝ)^k*A := by
    have hh := (powB k).trans (mul_le_mul_of_nonneg_left (bound k) (by positivity))
    rw [← mul_assoc, ← mul_pow] at hh
    norm_num at hh
    exact hh
  have ht : Tendsto (fun k : ℕ => (25/32:ℝ)^k*A) atTop (𝓝 0) := by
    simpa using (tendsto_pow_atTop_nhds_zero_of_lt_one
      (by norm_num : (0:ℝ) ≤ 25/32) (by norm_num : (25/32:ℝ) < 1)).mul_const A
  have hs := le_of_tendsto_of_tendsto tendsto_const_nhds ht (Eventually.of_forall dh)
  nlinarith [sq_nonneg (p 0)]

end SignedIntervalAudit

#print axioms SignedIntervalAudit.orientedFront
#print axioms SignedIntervalAudit.weightedContribution
#print axioms SignedIntervalAudit.signLossRequired
#print axioms SignedIntervalAudit.signedCost
#print axioms SignedIntervalAudit.conditionalUniqueness

namespace SignedIntervalAudit
/- Within one interval of time with fixed incidence list, store the speed
   of each internal interface and the constant density and flux to its right. -/
structure Interface where
  speed : ℝ
  density : ℝ
  flux : ℝ

def lateral (A B b : ℝ) := b*A - B

def integralSlope (A l r : ℝ) : List Interface → ℝ
  | [] => (r-l)*A
  | j::js => (j.speed-l)*A + integralSlope j.density j.speed r js

def insideCost (A B : ℝ) : List Interface → ℝ
  | [] => 0
  | j::js => (j.flux-B-j.speed*(j.density-A)) + insideCost j.density j.flux js

def atRight (A B r : ℝ) : List Interface → ℝ
  | [] => lateral A B r
  | j::js => atRight j.density j.flux r js

theorem movingIntegral (js : List Interface) (A B l r : ℝ) :
    integralSlope A l r js = atRight A B r js - lateral A B l + insideCost A B js := by
  induction js generalizing A B l with
  | nil =>
    simp only [integralSlope, insideCost, atRight, lateral]
    ring
  | cons j js ih =>
    simp only [integralSlope, insideCost, atRight]
    rw [ih j.density j.flux j.speed]
    unfold lateral
    ring

def alternating : List ℝ → ℝ
  | [] => 0
  | x::xs => x - alternating xs

theorem eraseMeeting (front back : List ℝ) (z : ℝ) :
    alternating (front ++ (z :: z :: back)) = alternating (front ++ back) := by
  induction front with
  | nil =>
    simp only [List.nil_append, alternating]
    ring
  | cons a rest ih =>
    simp only [List.cons_append, alternating]
    rw [ih]

theorem signedBoundary (top bottom initialForm finalForm line source c error : ℝ)
    (paths : top ≤ bottom + c*line + error)
    (area : finalForm - initialForm = line + source) :
    top ≤ bottom + |c| * (|finalForm| + |initialForm| + |source|) + error := by
  have bound : |line| ≤ |finalForm| + |initialForm| + |source| := by
    have h : line = finalForm - initialForm - source := by linarith
    rw [h]
    exact (abs_sub _ _).trans (add_le_add_left (abs_sub _ _) _)
  have hp := mul_le_mul_of_nonneg_left bound (abs_nonneg c)
  rw [← abs_mul] at hp
  linarith [le_abs_self (c*line)]
end SignedIntervalAudit

#print axioms SignedIntervalAudit.movingIntegral
#print axioms SignedIntervalAudit.eraseMeeting
#print axioms SignedIntervalAudit.signedBoundary
