import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity

namespace Ballistic

-- Use a sequence whose zeroth term can encode the trial parameter as well.
theorem list_countable {V X : Type} [MetricSpace X]
    (A : V → ℕ → X) (L : V → X) (dense : ℕ → X)
    (basis : ∀ x : X, ∀ e : ℝ, 0 < e → ∃ k, dist x (dense k) < e)
    (conv : ∀ u : V, ∀ e : ℝ, 0 < e → ∃ N : ℕ, ∀ n ≥ N, dist (A u n) (L u) < e)
    (sep : ∀ u : V, ∃ e : ℝ, 0 < e ∧
        ∀ v : V, (∀ n : ℕ, dist (A u n) (A v n) < e) → u = v) :
    Countable V := by
  classical
  let Code := Σ N : ℕ, (Fin N → ℕ) × ℕ
  let repr : Code → ℕ → X := fun c n =>
    if h : n < c.1 then dense (c.2.1 ⟨n,h⟩) else dense c.2.2
  choose e he hs using sep
  have cover : ∀ u : V, ∃ c : Code, ∀ n, dist (A u n) (repr c n) < e u / 3 := by
    intro u
    have hp : 0 < e u / 6 := by have := he u; linarith
    obtain ⟨N, hN⟩ := conv u _ hp
    obtain ⟨k, hk⟩ := basis (L u) _ hp
    choose f hf using (fun n : Fin N => basis (A u n.val) _ hp)
    refine ⟨⟨N, f, k⟩, ?_⟩
    intro n
    by_cases hn : n < N
    · simp only [repr, dite_eq_left hn]
      have h : dist (A u n) (dense (f ⟨n, hn⟩)) < e u / 6 := hf ⟨n,hn⟩
      linarith
    · simp only [repr, dite_eq_right hn]
      linarith [dist_triangle (A u n) (L u) (dense k), hN n (le_of_not_gt hn)]
  choose code close using cover
  have aux : ∀ u v, code u = code v → e v ≤ e u → u = v := by
    intro u v h huv
    apply hs u v
    intro n
    have H := close u n
    rw [h] at H
    linarith [close v n, he u, dist_triangle_right (A u n) (A v n) (repr (code v) n)]
  have inj : Function.Injective code := by
    intro u v h
    rcases le_total (e v) (e u) with h' | h'
    · exact aux u v h h'
    · exact (aux v u h.symm h').symm
  exact Function.Injective.countable inj

-- The two translation directions can reach any displacement.
theorem plane (a b c d x y : ℝ) (h : a*d-b*c ≠ 0) :
    ∃ s t : ℝ, s*a+t*c=x ∧ s*b+t*d=y := by
  refine ⟨(x*d-y*c)/(a*d-b*c),(a*y-b*x)/(a*d-b*c),?_⟩
  constructor <;> rw [div_mul_eq_mul_div, div_mul_eq_mul_div, ← add_div] <;> apply (div_eq_iff h).mpr <;> ring

theorem shear (t T y w u v : ℝ) (h : T ≠ 0) :
    y+t*(w-v) - (t/T)*(T*(u-v)) = y+t*(w-u) := by
  field_simp
  ring

theorem inverse_weight (p b K : ℝ) (hp : 0 < p)
    (hb : 0 ≤ b) (hc : b ≤ K*p) :
    p*(b/p-b)^2+(1-p)*b^2 ≤ K*b := by
  have ident : p*(b/p-b)^2+(1-p)*b^2 = b^2/p-b^2 := by
    field_simp
    ring
  rw [ident]
  have h : b^2/p ≤ K*b := (div_le_iff₀ hp).mpr (by nlinarith [mul_le_mul_of_nonneg_left hc hb])
  nlinarith

end Ballistic
