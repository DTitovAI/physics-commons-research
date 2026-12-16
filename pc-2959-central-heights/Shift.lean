import Std

/- Shift on one odd region. The outside heights are unchanged.
   Edge is undirected and T is a unit shift with inverse S.
   The cut assumptions follow from the heights (1,0) and the parity rule. -/
namespace PathCut
variable {V : Type}
def step (a b : Int) : Prop := a = b+1 ∨ b = a+1
def legal (G : V → V → Prop) (h : V → Int) : Prop :=
  ∀ x y, G x y → step (h x) (h y)

structure Region (V : Type) where
  G : V → V → Prop
  symm : ∀ x y, G x y → G y x
  T : V → V
  S : V → V
  back : ∀ x, T (S x) = x
  move : ∀ x, G x (T x)
  shift : ∀ x y, G x y → G (T x) (T y)
  inside : V → Bool
  oddCut : ∀ x y z, G x y → G x z → inside x = true →
    inside y = false → inside z = true → inside (T z) = true

variable (D : Region V)
def edgeValues (h : V → Int) : Prop :=
  ∀ x y, D.G x y → D.inside x = true → D.inside y = false → h x = 1 ∧ h y = 0
def image (h a : V → Int) (x : V) : Int :=
  if D.inside x then (if D.inside (D.T x) then 1 - h (D.T x) else a x) else h x
def inverse (g : V → Int) (x : V) : Int :=
  if D.inside x then (if D.inside (D.S x) then 1 - g (D.S x) else 1) else g x

theorem recover (h a : V → Int) (hc : edgeValues D h) (x : V) :
    inverse D (image D h a) x = h x := by
  cases hx : D.inside x with
  | false => simp [inverse, image, hx]
  | true =>
    cases hs : D.inside (D.S x) with
    | true =>
      simp [inverse, image, hs, D.back, hx]
      omega
    | false =>
      have adj := D.move (D.S x)
      rw [D.back] at adj
      have eq := (hc _ _ (D.symm _ _ adj) hx hs).1
      simp [inverse, hs, hx, eq]

theorem slot (h a : V → Int) (x : V) (hx : D.inside x = true)
    (ht : D.inside (D.T x) = false) : image D h a x = a x := by
  simp [image, hx, ht]

theorem free (h a : V → Int) (hc : edgeValues D h)
    (x y : V) (adj : D.G x y) (hx : D.inside x = true)
    (ht : D.inside (D.T x) = false) : image D h a y = 0 := by
  cases hy : D.inside y with
  | false => simp [image, hy, (hc _ _ adj hx hy).2]
  | true =>
    have u := D.oddCut _ _ _ (D.move x) adj hx ht hy
    have b := (hc _ _ (D.shift _ _ (D.symm _ _ adj)) u ht).1
    simp [image, hy, u, b]

theorem cutOK (h a : V → Int) (hc : edgeValues D h) (hl : legal D.G h)
    (ha : ∀ v, step (a v) 0)
    (x y : V) (adj : D.G x y) (hx : D.inside x = true)
    (hy : D.inside y = false) : step (image D h a x) (image D h a y) := by
  obtain ⟨p,q⟩ := hc _ _ adj hx hy
  have r := hl _ _ (D.move x)
  have t := ha x
  cases ht : D.inside (D.T x) <;> simp only [image,hx,hy,ht] <;>
    simp_all only [step, Bool.false_eq_true, ↓reduceIte] <;> omega

theorem edges (h a : V → Int) (hc : edgeValues D h) (hl : legal D.G h)
    (ha : ∀ v, step (a v) 0) : legal D.G (image D h a) := by
  intro x y adj
  cases hx : D.inside x <;> cases hy : D.inside y
  · simpa [image,hx,hy] using hl _ _ adj
  · have b := cutOK D h a hc hl ha y x (D.symm _ _ adj) hy hx
    unfold step at *
    omega
  · exact cutOK D h a hc hl ha x y adj hx hy
  · cases tx : D.inside (D.T x) with
    | false =>
      rw [slot D h a x hx tx, free D h a hc x y adj hx tx]
      exact ha x
    | true =>
      cases ty : D.inside (D.T y) with
      | false =>
        rw [free D h a hc y x (D.symm _ _ adj) hy ty, slot D h a y hy ty]
        have b := ha y
        unfold step at *
        omega
      | true =>
        have b := hl _ _ (D.shift _ _ adj)
        simp [image,hx,hy,tx,ty]
        unfold step at *
        omega

theorem range_bound (h a : V → Int) (m : Int) (hm : 2 ≤ m)
    (hh : ∀ v, 1-m ≤ h v ∧ h v ≤ m) (ha : ∀ v, step (a v) 0) (x : V) :
    1-m ≤ image D h a x ∧ image D h a x ≤ m := by
  have p := hh x
  have q := hh (D.T x)
  have r := ha x
  unfold step at r
  unfold image
  split
  · split <;> omega
  · omega
end PathCut
