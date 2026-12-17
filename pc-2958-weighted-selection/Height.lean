import Std

namespace Height

theorem strip_transfer (b h : Int) (lo : 1-b ≤ h) (hi : h ≤ b) :
    1-b ≤ (2-h)-1 ∧ (2-h)-1 ≤ b ∧ 2-(2-h)=h := by omega

theorem extra_flip (b h : Int) (lo : 1-b ≤ h) (neg : h < 0) :
    1-b ≤ -h ∧ -h ≤ b := by omega

theorem pinned_edge (x y : Int) (hx : x ≤ 0) (hy : 0 < y) (d : y-x ≤ 1) :
    x = 0 ∧ 2-y = y := by omega

theorem swap_edge (a b c d : Int) (h : b+2 ≤ a) (hc : c ≤ d)
    (i : a-c ≤ 1) (j : d-b ≤ 1) :
    c = d ∧ a-d=1 ∧ c-b=1 := by omega

theorem negative_contact (m low r : Int) (h : low ≤ m-2) (hr : 3 ≤ r) :
    max low (m+1-r) ≤ m-2 := by omega

theorem last_two (m x y z t : Int) (hh : m+1 ≤ x) (hl : t ≤ m-2)
    (p : x-y ≤ 1) (q : y-z ≤ 1) (s : z-t ≤ 1) :
    y=m ∧ z=m-1 := by omega

#print axioms strip_transfer
#print axioms extra_flip
#print axioms pinned_edge
#print axioms swap_edge
#print axioms negative_contact
#print axioms last_two
end Height
