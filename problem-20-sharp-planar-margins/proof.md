# Sharp planar margins and the limits of the squarefree Gram certificate

## Statement

Use the six group characters of [Problem 20](https://openrsi.foundation/openrsi-physics/#task-lieb-permanental-dominance), with no degree or factorial multiplier. Write $P=\operatorname{per}-d_\chi^H$ on real positive semidefinite matrices of rank at most two. Define

* $m=\min P(A)$ for diagonal entries all one,
* $s=\max c$ with a **real** positive semidefinite Gram matrix for $P(A(x))-c\prod_{j>0}(1+x_j^2)$ in the specified squarefree basis. Here $A(x)$ is the Gram matrix of $(1,0),(1,x_1),\ldots,(1,x_{n-1})$.

Then $m$ is the largest constant multiplying $\prod_i A_{ii}$ in the matrix inequality. The real optimum $s$ is also the supremum for rational Gram certificates with unrestricted bit lengths. Exact specifications are given below. Each decimal in the next table is a lower endpoint, with an upper endpoint obtained by adding one unit in the last place. More digits are in [the exact run](verified.txt).

| Case | $m$ | $s$ |
|---|---:|---:|
| A4 | $3/2$ | $3/2$ |
| C5 | 6.548322786364281748 | 6.435790369109025838 |
| D5+ | 5.572529457880564341 | 5.360139386800583793 |
| D5− | $15/2$ | $15/2$ |
| F20_0 | $25/4$ | $25/4$ |
| F20_2 | 4.835665690980752844 | 4.439078797743608197 |

For A4, D5−, F20_0 the [submitted certificates](submission/proof.json) attain the common optimum. In each other case the submitted rational value $c_0$ satisfies $0<s-c_0<10^{-33}$. Thus any improvement within the 128-bit limits is smaller than $10^{-33}$. Whether the finite-format optimum is exactly $c_0$ in those cases is left open. The matrix theorem is confined to the stated real planar problem.

## 1. A finite Fourier expansion

A zero diagonal entry makes its row zero. Otherwise normalize all vector lengths, since each permutation product scales by the same product of squared lengths. Rotate the first vector to $(1,0)$. Let the unit vectors have angles $\theta_i/2$ and put $w_i=e^{i\theta_i}$, $\theta_0=0$. Independent sign changes preserve the products, so each variable ranges over one full circle. Inversion of the permutation leaves the product unchanged, which permits replacing the zero-extended character by its real part.

Put $F=2^nP$. Expand each doubled cosine of the difference of vector angles into two exponentials. The linear half-angle offsets telescope. On choosing bits $b_i\in\{0,1\}$ at all positions the frequency is $k_i=b_i-b_{\sigma^{-1}(i)}$. Thus
$$
F=\sum_k f_k\cos(k\cdot\theta),\qquad
f_k=\sum_{\sigma,b:\,b-b\circ\sigma^{-1}=k}(1-\operatorname{Re}\chi(\sigma)).
$$
Here $k\in\{-1,0,1\}^n$, $\sum k_i=0$. In order, the columns are the constant, the single positive frequency, the double positive frequency and the exceptional double with $\sum i k_i=0\bmod 5$ (in order four use the ordinary double throughout). The entries are per signed vector. Function expand in [verify.py](verify.py) checks the table by enumerating permutations and bits.

| Case | $K$ | $L$ | $M$ | $T$ |
|---|---:|---:|---:|---:|
| A4 |108|22|2|2|
| C5 |680|116|22|24|
| D5+ |640|112|20|24|
| D5− |720|120|24|24|
| F20_0 |600|100|20|20|
| F20_2 |680|124|20|28|

When $T=M$, with $e_j$ elementary symmetric in the $w_i$,
$$
 F=K-nB-\binom n2 M+B|e_1|^2+M|e_2|^2,\qquad B=L-(n-2)M>0.
$$
Indeed a given single frequency in $|e_2|^2$ occurs $n-2$ times. Equally spaced points attain the bound. Conversely $e_1=e_2=0$ implies $e_{n-j}=e_n\overline{e_j}=0$ for $j=1,2$, giving the regular polygon. This proves the three elementary rows.

## 2. Exact specification of the other three matrix optima

For C5, D5+ and F20_2 take the respective rows of [centers.txt](centers.txt). The first four entries give $K,L,M,T$. The last two give $a,b$ with common denominator $2^{28}$. Use **turns** for boxes and **radians** for derivatives. Let $B_*$ be the closed four-dimensional cube of radius $1/4096$ turns about $(a,b,-b,-a)$ in turns, excluding the fixed coordinate zero. For each row there is **exactly one stationary point** of $F$ in this cube. The exact answer is $F/32$ at that point. All minimizers are its images under the twenty affine index maps $i\mapsto l+ri\bmod 5$, $r\ne0$, renormalizing coordinate zero by subtracting its new angle. The table proves invariance under these maps. Simultaneous angle negation and index reversal also preserve the cube and $F$, so the unique point has form $(u,v,-v,-u)$. No symmetry restriction is used in locating the global minimum.

Equivalently solve the four real equations $\sum f_k k_j\operatorname{Im}\prod w_i^{k_i}=0$ on the four specified arcs of the unit circle. These are polynomial equations in the real and imaginary parts using conjugation for negative powers, together with four circle equations. The arc ends have algebraic coordinates. Invertibility of the angular Hessian makes the polynomial root nonsingular, hence isolated and algebraic. The neighborhood and equations specify exact values without rounding the angles.

### 2.1. Global exclusion

[cover.cpp](cover.cpp) starts at depth 2 with all $4^4$ cubes of side $2^{-2}$ turns. Every subdivision takes 16 children, with coordinates of centers odd integers divided by $2^{d+1}$. At each node pair the two signs of each nonconstant frequency and use one cosine with doubled coefficient $t_k$. Set
$$
 D=\sum t_k,\qquad C=\sum t_k\left(\sum_{j=1}^4 |k_j|\right)^2.
$$
For center $p$ and displacement of maximum norm at most $h=4/2^d$ radians (larger than the half side in radians), Taylor's inequality gives the lower bound
$$
 F(p)-h\|\nabla F(p)\|_1-\tfrac12Ch^2.
$$
This uses a bound on each cosine along the segment. Use the negative or the positive of the entire gradient, since only its norm occurs. In the program, $S=2^{48}$ and each tabulated cosine has absolute error at most $256/S$. With integer approximations $f$ and $g$ at scale $S$, the lower bound in these units is
$$
 f-256D-h(\|g\|_1+4\cdot256D)-SCh^2/2.
$$
The upper bound is the scaled value at the indicated dyadic center rounded outwards by $256D$. Discard only on strict inequality. Otherwise the patch test can stop a node if after an affine permutation and rebasing, **every** point lies in $B_*$. The difference of two coordinates has error at most $2^{-d}$ turns from the center difference. This is the radius added to each circular distance in the test, including the case when one coordinate is fixed. All remaining nodes subdivide. Depth exhaustion throws an error.

Integer details. Reduce by cosine symmetries to $x\in[0,\pi/2]$. The stored integer for $S\pi/2$ is its floor, checked by alternating bounds in Machin's formula in verify.py. Flooring the scaled reduced argument incurs less than $2/S$, and the scaled-down square has error less than $8/S$. In the cosine recurrence, true unsigned terms have magnitude below 2. The first computed term after 1 has error at most $5/S$. For subsequent terms a previous error $E/S$ incurs at most $((2.5E+16)/12+1)/S$, including integer division. Induction gives $E\le9$. Twelve such errors plus the order-26 remainder less than $1/S$ cost less than $256/S$. Only positive quantities are truncated in the recurrence. The largest frequency cost is 3160. Scaled sums and the sum of four absolute gradient components fit signed 64 bits. Products before division and comparisons after clearing dyadic denominators use signed 128 bits (even $2^{63}2^{42}$ fits). The deepest visited level is 16, below the safety limit 21.

| Case | nodes | discarded | contained by symmetry |
|---|---:|---:|---:|
| C5 | 83410080 | 78084670 | 112296 |
| D5+ | 80229600 | 75112226 | 103040 |
| F20_2 | 78270656 | 73282284 | 96472 |

The [transcript](cover.txt) includes the counts by depth. Each root-to-leaf path terminates. Compactness gives a minimizer, and at least one minimizer therefore lies in the indicated cube.

### 2.2. Uniqueness and enclosure

For a rational test point use the two integers in field 3 of the case array in [model.json](model.json), each divided by $10^{48}$. Apply $t\mapsto(1-t^2+2it)/(1+t^2)$ and complete by reflection. Exact Taylor bounds through degree 30 verify that each complex coordinate differs from the dyadic center's circle coordinate by less than $2^{-24}$. A chord for circular distance $d\le1/2$ turns has length $2\sin(\pi d)\ge4d$. We use the weaker turn error $2^{-24}$.

In radians the test Hessian strictly exceeds $20I$ by rational elimination. Row $j$ changes in absolute row-sum norm by at most
$$
 \left(\sum_k f_k|k_j|\|k_{1:4}\|_1^2\right)(44/7)(1/4096+2^{-24})<15.
$$
The maxima of the sums are 8864, 8416, 9072 respectively. Symmetry of the Hessian gives a uniform lower bound $5I$ on the cube in lifted coordinates. A global minimizer in the cube is stationary on the torus even if on a box boundary. Strict convexity now gives uniqueness. At the rational point $p$ the bounds
$$
 (F(p)-\|\nabla F(p)\|_2^2/10)/32\le m\le F(p)/32
$$
follow by minimizing the strong convexity quadratic. The local test certifies a squared gradient below $10^{-84}$ and common first forty fractional digits. This completes the global proof in combination with the cover.

## 3. Exact optimality in the squarefree Gram problem

Write $z$ for the lexicographically ordered squarefree basis. Its squared norm is the diagonal product in the polynomial chart. For every real Gram representation the coefficient at each exponent $k$ fixes the sum of entries in the class $i+j=k$ of bit indices. A symmetric matrix $Y$ constant on each such class consequently evaluates all representations equally by the trace pairing. If $Y\succeq0$ and $\operatorname{tr}Y=1$, every feasible $c$ satisfies
$$
 c\le\langle C,Y\rangle
$$
for **any** Gram representative $C$ of the polynomial at zero margin. This applies even to representations without any imposed symmetry. Every feasible margin also bounds the matrix problem from below by rescaling the vectors into the chart and using continuity.

In the three elementary cases equality follows from section 1 and the submitted matrices, checked by exact expansion and elimination. For each remaining case the following specifications use rational data in model.json.

* The case array is $[C,x_0,\text{two circle numerators}]$. The common arrays q and y give directions $Q_1,\ldots,Q_{11}$ and matrices $Y_0,\ldots,Y_{13}$. Put $Q=C+\sum_{i=1}^{11}x_i Q_i$, $Y=Y_0+\sum_{j=1}^{13}x_{11+j}Y_j$ using a variable $x$ with 24 entries. $Q_1=-I$, so $x_1$ is the margin. The verifier checks every coefficient class of every direction and every trace and moment condition. The basis came from grouping entries by simultaneous multiplication of indices by 2 modulo 5, transposition and even total degree. Completeness of the basis is unnecessary.
* Let $G(x)$ be the 24 entries of $QY+YQ$ indexed by eqs, zero-based. The verifier expands each of the 256 entries as a coefficient vector on the affine tensor basis $(1,x_1,\ldots,x_{11})\otimes(1,x_{12},\ldots,x_{24})$. Each is identically zero or identical to one selected entry.
* The exact specification of $s$ is coordinate 1 of the unique zero of $G$ in the closed maximum-norm ball of radius $\delta=10^{-40}$ around the supplied rational center $x_0$.

To prove this, the verifier inverts the Jacobian at the center exactly to obtain $W$. For each component of $G$ sum the absolute values of its mixed quadratic coefficients, take the maximum and double it to give $L_*$. The affine Jacobian therefore changes by at most $L_*\delta$ in maximum absolute row-sum norm. The rational comparisons are
$$
 \|WG(x_0)\|_\infty<\delta/2,\qquad
 \|W\|_\infty L_*\delta<1/2.
$$
The map $x\mapsto x-WG(x)$ is a strict contraction into the ball. Its fixed point solves all entries of the anticommutator. The Jacobian stays invertible, so this is also an isolated algebraic specification.

At the center $Q+Y\succ I/1000$ by rational elimination, and the sum of the direction norms times $\delta$ is below $1/1000$. Hence $Q+Y$ is positive definite at the root. Since $(Q+Y)^2=(Q-Y)^2$, uniqueness of the positive square root gives $Q+Y=|Q-Y|$. The two matrices are the positive and negative parts of $Q-Y$, hence positive semidefinite with $QY=0$. The primal margin equals the dual upper bound. For arbitrary rational precision, approximate the free primal coefficients by rationals and decrease the margin by a rationally chosen amount dominating the perturbation norm. This proves the unrestricted rational supremum assertion.

As a separate quantitative check, the verifier takes $Y$ at the rational center, adds $10^{-38}I$ and divides by $1+16\cdot10^{-38}$. It verifies positive definiteness and the trace bound by exact arithmetic. In every hard case the gap between this rational upper bound and the submitted certificate is less than $10^{-33}$. This last bound needs neither contraction nor angular minimization.

No statement here settles the full complex Hermitian conjecture, the exact finite encoding optimum in the three strict-gap rows, or a benchmark priority claim.
