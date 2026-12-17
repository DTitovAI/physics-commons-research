import Std

/- Auxiliary finite checks for the four-particle factor. Site zero is the low bit. -/
namespace Block
def core : List Nat :=
  [480,720,816,840,900,1200,1224,1320,1348,1410,1560,1572,1602,
   2160,2216,2244,2328,2340,2370,2580,2594,4200,4248,4260,4290,4372,4386]

def rev (x : Nat) : Nat :=
  (List.range 14).foldl (fun a i => 2*a + (x/2^i)%2) 0

set_option maxRecDepth 10000
set_option maxHeartbeats 8000000

theorem odd_pairs :
    core.all (fun x => core.contains (rev x) && rev (rev x) == x) = true ∧
    core.filter (fun x => x < rev x) = [840,900,1348,1410,1572,1602,2370,2594] ∧
    rev 4626 = 4626 := by decide +kernel

def counts (x : Nat) : Nat × Nat :=
  (List.range 6).foldl (fun a i =>
     let b := (x/2^i)%2
     (a.1+b, a.2+b*i)) (0,0)

def next (x : Nat) : List Nat :=
  (List.range 64).filter fun y => y != x && counts y == counts x

def destinations (x : Nat) (i : Nat) : List Nat :=
  let a := x / 2^i % 64
  (next a).map fun b => x - a*2^i + b*2^i

def test (x : Nat) : Bool :=
  (List.range 9).all fun i =>
    (destinations x i).all fun y => y == 4626 || core.contains y

theorem only_exit : core.all test = true := by decide +kernel

theorem cancellation (c d : Int) (same : c = d) (u : Int) :
    c*u + d*(-u) = 0 := by
  subst d
  rw [Int.mul_neg, Int.add_right_neg]

#print axioms odd_pairs
#print axioms only_exit
#print axioms cancellation
end Block
