# A sharp restricted infimum for strictly jammed subpackings of fcc

Use the lattice $L=\{p\in\mathbb Z^3:\sum p_i\ \text{even}\}$ with nearest-neighbor set $D$, the twelve permutations of $(\pm1,\pm1,0)$. In a nonempty periodic subset $P$ impose the following local condition.

**(P)** At each occupied $p$ there exist three independent vectors $d\in D$ with both $p+d$ and $p-d$ occupied.

The three directions can vary at every site. In particular they need not extend into straight infinite chains. We do not assume (P) follows from strict jamming.

**Theorem.** Condition (P) implies occupation of at least half the lattice. In the equality case every occupied site has exactly six contacts. For spheres of radius $1/\sqrt2$ on $P$ the infimum under (P) and strict jamming, even requiring strict jamming on every finite period enlargement, is therefore $\pi/(6\sqrt2)$, and it is not attained.

## 1. Local counting facts

For each site $x$, occupied or vacant, write $S_x=\{d\in D:x+d\in P\}$ and $k_x=|S_x|$. Call $a$ any signed Cartesian unit vector. A cap is $C_a=\{d\in D:a\cdot d=1\}$, with belt $B_a=\{d\in D:a\cdot d=0\}$. Each set has four members. Let $A(S)=\{a:C_a\subseteq S\}$.

Here is the complete finite part of the proof. The attached file masks.py checks it by determinants and finite set operations, without an optimization oracle. The mask tests give necessary local conditions. In particular, the counts below refer to masks that pass those tests. At an occupied center use the test that $S$ contains three independent opposite pairs. At a vacant center with mask $S$ mark $H=\{0\}\cup(D\setminus S)$ vacant. For every $d\in S$ require three independent opposite pairs among the steps $u\in D$ with $d+u\notin H$. Outside this neighborhood everything is provisionally allowed. Enumerating the $2^{12}$ masks gives the following facts.

* At a vacant center with nonempty mask, no adjacent vacant site $v$ can have an empty mask. Indeed, for every candidate $v\in D\setminus S$ marking $\{v\}\cup(v+D)$ vacant as well either conflicts with $S$ or fails the same test. Connectivity of $L$ and nonemptiness of $P$ now exclude empty masks everywhere. If there were one, a path to the occupied set would encounter a vacant site with nonempty mask immediately next to an empty one.
* For a vacant center the possible nonempty mask counts at sizes $4,6,7,8,9,10,11,12$ are $6,16,12,33,52,42,12,1$, respectively, with all other sizes absent. Size four consists exactly of the six caps.
* For occupied centers $|A(S)|\le k-6$. Equality with a cap requires $k=7,8,12$. In the first two cases the belt of each present cap is empty and at least three members of the opposite cap are present.
* For vacant centers of size $k\ge6$, $\sum_{a\in A(S)} |B_a\cap S|\le 4(k-6)$. Equality with a cap requires $k=7,12$. At seven the cap opposite each present cap has exactly one member in $S$.

For clarity about the four-neighbor exception consider a hole $y=0$ with $S=C_a$, $a=(1,0,0)$. At $(1,1,0)$ the only available opposite axes are $(1,-1,0),(0,1,1),(0,1,-1)$. All are forced. Rotations around $a$ give the other three cases. Consequently $z=2a$ is occupied, the four sites $\pm 2e_2,\pm 2e_3$ are occupied (here $e_j$ are Cartesian), and each site $z+u$, $u\in B_a$, sees a complete cap $C_{-a}$. In particular $y+u$ cannot be another four-hole of the same orientation, since it has an occupied neighbor in its belt. The verifier also checks these implications by intersecting all admissible triples at each of the four neighbors.

## 2. Assigning the deficits

Use a sufficiently large multiple of a period so all local neighborhoods can be treated in the infinite lattice, and count periodically. A hole $y$ with $S_y=C_a$ assigns its deficit of 2 as follows.

* Assign 1 to $z=y+2a$.
* Assign $1/4$ to each $z+u$, $u\in B_a$.

Each recipient $x$ sees $C_{-a}$. Fix a cap direction $b$ at a recipient. Its possible sources are $x+2b$ centrally, or the four $x+2b+u$ laterally, all facing $-b$. A central source excludes the four lateral ones by the preceding forced-neighbor observation. Thus the load per cap is at most 1. At a vacant recipient a central charge is impossible, and a lateral source at $x+2b+u$ requires $x+u$ occupied. This gives exactly the two capacity bounds in Section 1. No four-hole receives a charge, since it is vacant and its sole cap has an empty belt.

Write $F$ for the set of four-neighbor vacancies and $r_x$ for the assigned load. We have $\sum_{x\notin F}r_x=2|F|$ and $r_x\le k_x-6$ off $F$. Therefore $\sum_x(k_x-6)\ge0$. Every occupied site contributes 12 to $\sum_x k_x$, which proves the half bound.

## 3. Strictness

At equality every recipient must saturate all its allowed capacity. A site of degree 12 receiving a lateral charge cannot saturate. In fact it would need load 1 on every cap. For a lateral source $x+2a+b+c$ with $a,b,c$ mutually perpendicular signed unit vectors, the point $x+a+2b+c$ must be occupied, by the source cap facing $-a$. This prevents saturation of the $b$ cap at $x$. The point is one of its four possible lateral sources, and is also in the necessarily vacant belt of its possible central source $x+2b$.

Suppose a four-hole $y$ exists and consider its occupied central recipient $z$. By Section 1, saturation leaves degrees 7, 8 or 12. If 12, all four lateral recipients are occupied. At any of them a lateral charge uses a cap with a nonempty belt (it contains the step to $z$), forcing degree 12 for saturation, which was just excluded. For degree 7 or 8 the belt of $z$ is empty, so all four lateral recipients are vacant. Write the direction from $y$ toward $z$ as $a$. At least three of $z+C_a$ are occupied. Two of these have the form $z+a+b,z+a+c$ for perpendicular lateral unit directions $b,c$. Hence the lateral recipient $z+b+c$ has at least two occupied neighbors in $C_a$, opposite its full $C_{-a}$. This rules out saturation at degree 7. Degree 12 is already impossible. Thus there are no four-holes at equality, so every degree is 6.

For $N$ spheres in a period, six contacts per sphere give $3N$ scalar contact rows including periodic images. With translations and rotations removed there are $3N-3+6=3N+3$ displacement and symmetric strain variables. A nonzero kernel vector exists. Choose its sign for nonpositive trace of the strain. Straight displacements with this cell increment do not shorten any contact because the linear term vanishes and the quadratic term is nonnegative. Noncontacts retain clearance for a small step by periodic discreteness and uniform invertibility of the deformed cell. Volume does not increase, since $\log\det(I+tH)\le t\operatorname{tr}H$ for small $t>0$ and symmetric $H$. This is a genuine unjamming motion.

Finally, in the construction of proof.md every base site has three independent pairs. At a new site on an outer layer of a slab there are two independent tangential pairs and at least two choices of an inclined pair, since only one lateral parity is missing in the adjacent exterior kagome layer. In the middle layer all neighbors are present. Thus (P) holds throughout. The analytic family approaches the bound from above, completing the proof.
