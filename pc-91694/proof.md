# Exact mixed-channel error for a multiply controlled Z with two-site number conservation

Denis Titov · [PC-91694](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91694) · proposed full solution

## 1. Answer

In [Xiaotian Li's formulation](https://github.com/OpenRSI-Foundation/physics-commons/issues/16476), the target $V$ flips the sign of the all-ones basis state. Each circuit is a finite product of one- and two-qubit gates commuting with total excitation number. All pairs are available. Mixing is classical and fixed before seeing the input. With the trace norm convention of the question, for **every** $n\ge5$ I get
$$
\boxed{\displaystyle
 e_n=
 \begin{cases}
 2\sin^2\!\big(\pi/[4(n-1)]\big) & n\ \text{odd},\\
 2\sin^2\!\big(\pi/[2n(n-2)]\big) & 4\mid n,\\
 2(1-R_n^2) & n\equiv 2\pmod 4.
 \end{cases}}
\tag{1}
$$
In the third line $R_n$ is given by the **finite algebraic root formula** in §5, using just six charge sectors from $n=14$ onwards. It uses polynomial determinants, univariate real roots, comparisons and arithmetic. It needs neither a continuous optimization oracle nor a limit. It can be very large. A second formula in §6 uses a three-angle mesh with an explicit error bound. The brackets in §7 use much smaller rational certificates. The first two lines use one conjugate pair of circuits. In particular the error is of order $n^{-2}$ along odd sizes and $n^{-4}$ along even sizes, by (6) and the existing upper bounds below. The third line of (1) needs at most $2(s+1)$ circuits with $s=7,8,6$ at $n=6,10,\ge14$, respectively. There is a strict benefit already at six qubits over every single conjugate pair of sector-scalar corrections.

[Kurganskiy](https://arxiv.org/abs/2612.39981), Proposition 3.1, Theorem 4.2 and the concluding question (i), gives the larger-locality benchmark $2\sin^2(\pi/2^n)$ for this target at locality $n-1$ and develops sector Bell witnesses. Li’s proposal credits its review for the four-qubit construction and controlled-Z improvement. The proposal records the two-site upper bounds $2\sin^2(\pi/(2n))$ for odd $n$ and $2\sin^2(\pi/[n(n-1)])$ for even $n$, and the solution for $n=4$. Here the witness probabilities and the correcting phases are matched simultaneously over multiple determinant constraints. This answers the specified target at locality two. General targets and other localities in question (i) are outside the claim.

## 2. Exactly which relative determinants can occur?

Let $d_q=\binom nq$ be the dimension at charge $q$. For a circuit $U$ work with $W=V^\dagger U$. Write $\det W_q=e^{i d_q\theta_q}$, allowing all choices of roots. Define
$$
 A_q=(q-1)\binom{n-1}q,\quad B_q=n\binom{n-2}{q-1},\quad
 C_q=\binom{n-2}{q-2},\qquad
 F_q(\theta)=A_q\theta_0-B_q\theta_1+d_q\theta_q-C_q\theta_n .
$$
A tuple is feasible precisely when it satisfies (2).
$$
 F_q(\theta)\equiv C_q\pi \pmod {2\pi},\qquad 2\le q\le n-1.
\tag{2}
$$
In particular the angles may be independently chosen as the roots with largest real part. The coefficients of $\theta_1$ are divisible by $d_1=n$. The endpoint dimensions are one. Equations (2) allow a common phase shift and simultaneous negation.

To prove necessity, take Hermitian logarithms on each gate's charge blocks. The normalized trace of a lifted two-site logarithm on sector $q$ is a polynomial of degree at most two in $q$. Its diagonal entries on local strings $00,01,10,11$ have weights
$$
 \big((n-q)(n-q-1),\ q(n-q),\ q(n-q),\ q(q-1)\big)/[n(n-1)].
$$
The one-site version is affine. Determinants multiply, so $\det U_q=e^{i d_q P(q)}$ for one quadratic (or lower) real polynomial $P$. Interpolating at $0,1,n$ gives
$$
 d_qP(q)=-A_qP(0)+B_qP(1)+C_qP(n).
$$
Use $P(0)\equiv\theta_0$, $P(1)\equiv\theta_1\bmod(2\pi/n)$ and $P(n)\equiv\theta_n+\pi$, with modulus $2\pi$ at the endpoints. This proves (2).

Conversely take those three values exactly. The diagonal circuit $e^{iP(Q)}$ is a product of commuting one- and two-site phases since the occupation projectors are idempotent. Its determinants agree with those of $V\bigoplus_q e^{i\theta_q}I_{d_q}$. One can implement the remaining special unitaries independently, as also follows from [Marvian, Theorem 2 and §IV D](https://arxiv.org/abs/2302.12466).

Here is a direct finite implementation. On sites $i,j$ take either Pauli $X$ or $Y$ on the span of $10,01$, extended by zero, and call it $T$. Conjugating by the product of controlled Z gates from $i$ to a subset $S$ of spectator qubits gives $T\prod_{\ell\in S} Z_\ell$. For each fixed $T$ the conjugates commute. Their signed average with signs $(-1)^{\sum_{\ell\in S}b_\ell}$ over all subsets is exactly $T$ times the spectator pattern projector for $b$. Thus continuous rotations on any single such edge use a finite product, with angles divided by $2^{n-2}$ and signed. The two axes give all two-level special unitaries. Swaps of unequal bits connect each weight sector, so by moving basis vectors along paths with signed swaps we can apply arbitrary two-level special unitaries there. Ordinary elimination and diagonal phase differences generate the whole sector special unitary group. This also shows sufficiency without a density or closure assumption.

## 3. The channel minimax identity

Let $S$ contain $0,1,n$. Let $T_S$ be the compact phase set on $S$ defined by (2) for $q\in S\setminus\{0,1,n\}$. Every point extends to all sectors by solving the omitted equations separately, with $|\theta_q|\le\pi/d_q$ on omitted sectors. Define
$$
 R(S)=\min_{\alpha\in\Delta(S)}\max_{\theta\in T_S}
          \sum_{q\in S}\alpha_q\cos\theta_q
 =\max_{\mu}\min_{q\in S}\mathbb E_\mu\cos\theta_q .
\tag{3}
$$
Here $\Delta$ denotes probability weights and $\mu$ ranges over probability mixtures of points of $T_S$. The equality is finite-dimensional bilinear minimax applied to the compact convex hull of the cosine vectors and the simplex. Both extrema are attained and by Carathéodory at most $s+1$ points are needed, $s=|S|$. Common rotation gives $R(S)\ge0$.

**Lower bound, including nonscalar circuits.** For a $d$-dimensional unitary of determinant $e^{i\gamma}$ with $|\gamma|\le\pi$, the real trace divided by $d$ is at most $\cos(\gamma/d)$. For $d=1$ this is immediate. At a maximum over eigenangles with fixed sum modulo $2\pi$, all sines must agree by varying two angles oppositely. If any cosine is nonpositive, all have equal absolute value and the sum is at most $d-2\le d\cos(\pi/d)$ by the chord bound on $[0,\pi/2]$. Otherwise all angles agree modulo $2\pi$, and the closest root realizes the bound.

Use a minimizing $\alpha$ in (3). As input including a reference take $\sum_q\sqrt{\alpha_q}\,|\Phi_q\rangle$, with normalized maximally entangled vectors in the corresponding sectors. After undoing the target, the overlap with this vector for any circuit is $\sum_q\alpha_q\operatorname{Tr}(W_q)/d_q$. Rotate the circuit by a common phase to make the overlap real nonnegative. The trace bound and (2) bound it by $R(S)$. In a mixture the probability of projecting back onto the input is therefore at most $R(S)^2$. This binary test gives
$$
 e_n\ge 2(1-R(S)^2).
\tag{4}
$$

**Matching upper bound.** If $S$ contains every sector or
$$
 \cos(\pi/d_q)\ge R(S)\quad(q\notin S),
\tag{5}
$$
extend the maximizing mixture as above and pair each point equally with its negative. By §2 both are possible relative scalar corrections. For all sectors $\mathbb E\cos\theta_q\ge R(S)$. For any pure input with a reference, resolve the vector into orthogonal components $\sqrt{p_q}\,|u_q\rangle$ indexed by charge. The ideal minus actual output in this basis, omitting null components, is
$$
 M=\operatorname{diag}(\sqrt p)\,(\mathbf1\mathbf1^T-C)\,\operatorname{diag}(\sqrt p),
 \qquad C_{ij}=\mathbb E\cos(\theta_i-\theta_j).
$$
Pairing makes this real. It has trace zero and at most one positive eigenvalue since $C$ is positive semidefinite. Its entries are nonnegative, hence a largest Rayleigh quotient is attained at a nonnegative unit vector $v$. Put $y_i=\sqrt{p_i}v_i$. Then $\sum_i y_i\le1$ and
$$
 y^TCy=\mathbb E\left|\sum_i y_i e^{i\theta_i}\right|^2
 \ \ge\ R(S)^2\left(\sum_i y_i\right)^2.
$$
Consequently $\|M\|_1=2\lambda_{\max}(M)\le 2(1-R(S)^2)$. Convexity covers mixed inputs. This proves equality in (4) under (5). More generally any feasible mixture on all sectors with mean cosines at least $r\ge0$ gives this upper bound with $r$ in place of $R(S)$.
## 4. Elementary evaluations

Use principal angles throughout the bounds. If nonnegative coefficients $w_q$ of sum $W_0$ give $\sum w_q|\theta_q|\ge W_0\delta$ for every feasible vector, $0<\delta\le\pi/16$, then $R(S)\le\cos\delta$ by choosing $\alpha=w/W_0$. Indeed the tangent to cosine at $\delta$ lies above cosine on $[0,\pi]$. On the first half this follows by concavity. On the second half the difference of tangent and cosine is concave with nonnegative endpoint values, since $\cos\delta-(\pi-\delta)\sin\delta>-1$.

### Odd n

Write
$$
 D=F_{n-1}=(n-2)(\theta_0-\theta_n)-n(\theta_1-\theta_{n-1}).
$$
This is an odd multiple of $\pi$, so absolute row weights give $\delta=\pi/[4(n-1)]$. Attain it by taking $\theta_0=\theta_{n-1}=\delta$ and $\theta_1=\theta_n=-\delta$. Every other angle can be chosen within $\delta$ by (2), since $d_q\ge\binom n2\ge4(n-1)$ for $n\ge9$, with the small cases checked below.

### n divisible by four

Write $F=F_2$, $G$ for its reflected row (replace each $\theta_i$ by $\theta_{n-i}$). We have $G=F_{n-2}-(n-2)D$. Now $D$ is an even multiple of $\pi$, and $F,G$ are odd multiples because $\binom{n-2}2$ is odd. Take the absolute coefficients of $F+G$. The weights on each member of pairs $(0,n),(1,n-1),(2,n-2)$ are respectively
$$
 n(n-3)/2,\quad n(n-2),\quad \binom n2.
$$
Their sum is $4n(n-2)$. We claim the weighted absolute sum is at least $2\pi$. For $D\ne0$ the weights dominate the absolute coefficients of $D$. If $D=0$ and the signs of $F,G$ agree, use $|F+G|$. Otherwise use $|F-G-(n-2)D|=|F-G|$. The last row has absolute coefficients $(n-1)(n-4)/2,0,\binom n2$ on the respective pairs, also dominated. This proves the claim and gives $\delta=\pi/[2n(n-2)]$.

Attain it by setting $\theta_0=\theta_n=\theta_2=\theta_{n-2}=\delta$ and $\theta_1=\theta_{n-1}=-\delta$. Then $D=0$ and $F=G=\pi$. The remaining dimensions are at least $\binom n3\ge2n(n-2)$ for $n\ge16$.

### Small dimensions and a general bound

In both constructions write $L=\pi/\delta$, $s_i=\theta_i/\delta$ for $i=0,1,n$. For each remaining index use the centered residue
$$
 a_q=(C_qL-A_qs_0+B_qs_1+C_qs_n+L)\bmod(2L)-L,\qquad
 \theta_q=\delta\,a_q/d_q.
$$
For $q=2,\ldots,n-1$ the residues, including the already specified coordinates, are

| $n$ | $a_q$ in charge order |
|---|---|
|5|$-6,-10,5$|
|7|$21,5,19,-21,7$|
|8|$28,8,38,8,28,-8$|
|12|$66,100,-225,72,156,72,15,100,66,-12$|

All satisfy $|a_q|\le d_q$. Thus a single angle vector and its negative suffice in both elementary cases.

For any $n\ge5$ with $2\in S$, the absolute coefficients of $F_2$ alone sum to $2(n-1)^2$ and $F_2$ is an odd multiple of $\pi$. Hence
$$
 R(S)\le\cos\!\left(\pi/[2(n-1)^2]\right).
\tag{6}
$$

## 5. Finite root formula for n congruent to two modulo four

Choose $S_n$ by the rule below.
$$
 S_6=\{0,\ldots,6\},\quad S_{10}=\{0,1,2,3,7,8,9,10\},\quad
 S_n=\{0,1,2,n-2,n-1,n\}\ \ (n\ge14).
$$
The omitted dimensions are at least $210>162$ for $n=10$, and at least $\binom n3\ge2(n-1)^2$ for $n\ge14$. Thus (5) follows from (6). In particular the number of coordinates in the following formula is bounded independently of $n$.

Here are explicit polynomial and root operations defining $R_n$. The recipe is meant to specify an exact algebraic number even where the elementary formulas do not apply.

1. Put $S=S_n$, $s=|S|$ and $m=s+1$. Introduce real coordinates $r,g$, a vector $(h_q)_{q\in S}$, numbers $w_1,\dots,w_m$, and the real and imaginary parts of $z_{jq}$ for $j=1,\dots,m$, $q\in S$. Form the polynomial equations
$$
 \begin{aligned}
 |z_{jq}|^2&=1,\qquad \sum_j w_j^2=1,\qquad r=g^2,\\
 \sum_j w_j^2\operatorname{Re} z_{jq}&=r+h_q^2,\\
 z_{j0}^{A_q}\bar z_{j1}^{B_q}z_{jq}^{d_q}\bar z_{jn}^{C_q}&=(-1)^{C_q}
 \qquad(q\in S\setminus\{0,1,n\}).
 \end{aligned}
\tag{7}
$$
Use both real equations in the last line. Call the vector so far $x'$ and its length $l$. Add one coordinate $a$ and the equation $\|x'\|^2+a^2=l+1$. Let $x=(x',a)$ have length $b$ and let $P$ be the sum of squared residuals of all these equations. The extra sphere preserves all solutions of (7), since each coordinate has absolute value at most one. The real zero set is compact and nonempty by (3). Its largest $r$ is $R(S)$, since the weights in (3) can be written as $w_j^2$.

2. Set $K=2\deg P+1$. For an indeterminate $t$, use the $K^b$ monomials $x^\nu$ with $0\le\nu_i<K$. For each coordinate $i$ construct a square matrix $M_i(t)$ with column $\nu$ given by the coefficients of $x_i x^\nu$ after the following replacements. Whenever a factor $x_j^K$ occurs, take the least such $j$ and replace this factor by
$$
 \frac{t\,\mathbf{1}_{x_j=r}-\partial_j P(x)}{(K+1)t^2}.
\tag{8}
$$
The indicator is one for the coordinate named $r$ and zero for all other coordinates, irrespective of their values. Total degree drops in each replacement, so the expansion ends. In $\det(XI-M_i(t))$ take the coefficient of the **lowest power of $t$ with nonzero polynomial coefficient**, calling it $Q_i(X)$. These are Laurent polynomials in $t$ before taking the coefficient. Monicity in $X$ ensures a coefficient exists.

3. Let $Z_i$ be the finite set of real roots of $Q_i$. The answer in (1) uses
$$
 \boxed{\displaystyle R_n=\text{largest $r$ coordinate in }
      \left\{x\in\prod_{i=1}^b Z_i:P(x)=0\right\}.}
\tag{9}
$$
This is a finite list test with real algebraic numbers. The selected tuple itself specifies the mixing weights and phases. Extend omitted coordinates by their nearest roots and pair with conjugates as in §3.

**Why this root test works.** For each real $t>0$ choose a global maximizer $x(t)$ of
$$
 t r-P(x)-t^2\sum_i x_i^{K+1}.
$$
It exists by coercivity of the negative of the objective. Compare with any optimal zero $x_*$ of $P$ having $r_*=R(S)$. With $C_*=\sum_i x_{*,i}^{K+1}$,
$$
 0\le P(x(t))\le t(r(t)-r_*)+t^2 C_*,\qquad r(t)\ge r_*-tC_*.
$$
Since $P$ includes $(\|x\|^2-l-1)^2$, the points remain bounded for $0<t\le1$. Along a sequence tending to zero they converge to a zero of $P$ with $r=r_*$. Stationarity says exactly that (8) is valid at $x(t)$. Evaluating the monomials there gives a nonzero left eigenvector of every $M_i(t)$ with eigenvalue $x_i(t)$ (the constant monomial evaluates to one). After dividing each characteristic polynomial by its lowest power of $t$ and passing to the same subsequence, every limiting coordinate is a root of its $Q_i$. Thus the finite list contains an optimizer. The original polynomial test removes any spurious tuples. This proves (9), without assuming simple roots, isolated optimizers or nonsingular constraint gradients.

## 6. A smaller convergent formula with two-sided bounds

For $S=S_n$ in §5 take the $M^3$ triples of multiples of $2\pi/M$ modulo $2\pi$ for $\theta_0,\theta_1,\theta_n$. For each triple choose the other roots in (2) nearest zero. Form a matrix with these columns $(\cos\theta_q)_{q\in S}$. Let $r_M$ be the largest minimum coordinate of a convex combination of the columns, a finite linear program. All entries are real algebraic. For $M\ge2$ one has
$$
 r_M\ \le\ R_n\ \le\ r_M+\frac{n^2\pi^2}{2M^2}.
\tag{10}
$$
In particular use $M=2^j$, $j\ge1$, to write $R_n=r_2+\sum_{j\ge1}(r_{2^{j+1}}-r_{2^j})$ with nonnegative increments. This formula directly supplies achievable mixtures and dual probability vectors, using (5) for extension and (4) with the grid error added to the dual cosine bound and capped at one.

Indeed fix any probability vector $\alpha$ in (3). At a maximizing phase tuple keep each integer lift of (2) fixed and vary the three free angles. This gives an affine angle map in real coordinates and the weighted cosine sum is stationary there, even if another lift ties. For sup-norm increments at most $\pi/M$ the other angle increments have magnitude at most
$$
 \frac{\pi}{M}\frac{A_q+B_q+C_q}{d_q}
 =\frac{\pi}{M}\left(1+\frac{2(q-1)(n-q)}{n}\right)\le \frac{n\pi}{M}.
$$
Taylor's inequality gives the stated loss on rounding. Replacing each dependent angle by the closest root can only help. Take the minimum over $\alpha$ and use finite minimax to get (10). The grid contains the all-zero free triple, giving $r_M\ge0$. Thus (10) also yields stopping at any prescribed positive absolute error.
## 7. Certified examples and a strict mixing effect

The [standard-library check](check.py) proves the following brackets by rational arithmetic. They do not require evaluating the large determinants. Each endpoint in the table is multiplied by $10^{-12}$.

| $n$ | lower endpoint | upper endpoint | integer lifts after the initial bound |
|---|---:|---:|---:|
| 6 | 15233329520 | 15233329522 | 70 |
| 10 | 1230868511 | 1230868512 | 10 |
| 14 | 276470443 | 276470444 | 10 |

Here are details for reproducing and auditing the certificates. Use $x=\theta/\pi$ and $f(x)=1-\cos(\pi x)$. Put $J=\{0,\ldots,6\}$ at six and $J=\{0,1,2,n-2,n-1,n\}$ otherwise. This smaller set is sufficient for **lower** bounds even at ten. Take $C$ to be the matrix of rows $F_q$ on $J$ in increasing order, omitting the free indices $0,1,n$. The two lift vectors $Cx=k$ used for the upper bound are
$$
 (1,0,0,0),\ (1,2,2,0)\quad(n=6),\qquad
 (1,0,0),\ (1,2,0)\quad(n=10,14).
$$
The integer data in the script give the three free angles in each branch in units of $\pi\,10^{-14}$, then the first mixing fraction in units of $10^{-14}$, then the dual weights on $J$ up to normalization. The other entries are solved exactly and all omitted charges are completed by nearest residues. Let $U$ bound the largest mean loss $\mathbb E f(x_q)$ over **all** charges for this mixture. Conjugate pairing gives $e_n\le 2U(2-U)$.

For the lower bound take the normalized positive weights $w$ on $J$. We lower bound the minimum of $\sum w_i f(x_i)$ over all admissible lifts. It is enough to check principal coordinates giving loss at most $U$. Since $f(x)\ge 2x^2$ on $[-1,1]$ by the sine chord, and $8U<\min w_i$, these coordinates have $|x_i|<1/4$. For $G=C\operatorname{diag}(1/w_i)C^T$, Cauchy–Schwarz gives $k_j^2\le UG_{jj}/2$. Check every integer vector with the required parities in these ranges, taking the first entry positive by conjugation. On the quarter interval $f(x)\ge(23/5)x^2$ by the fourth-degree cosine bound. The least weighted square subject to $Cx=k$ is $k^TG^{-1}k$, by completing the square around $\operatorname{diag}(1/w_i)C^TG^{-1}k$. This excludes all but the two displayed lifts in each example.

For either remaining lift, take the tangent to the convex weighted loss at the corresponding primal vector restricted to $J$. If the gradient is $g$, subtract $C^T v$ from it, choosing $v$ to cancel the pivot coordinates, which is allowed since both points have the same lift. The loss is bounded below by the value at the primal point minus $\|g-C^Tv\|_1$, as all coordinate differences are at most one. The script chooses $v$ using the approximate gradient and subtracts an additional error bound for the original gradient. Any resulting common lower bound $l$ on the loss, with $0\le l\le U$, yields $e_n\ge 2l(2-l)$ by the overlap test in §3.

For clarity, Machin's identity $\pi=16\arctan(1/5)-4\arctan(1/239)$ and alternating bounds enclose $\pi$ to $10^{-23}$. At $|x|\le1/4$ the trigonometric arguments are smaller than one in magnitude. The retained cosine and sine series have errors at most $1/26!$ and $1/25!$ before rounding $\pi$. The script allows $2\cdot10^{-23}$ for each function value $f$ and $10^{-22}$ in total for the weighted gradient in the 1-norm. The latter follows from $\sum w_i=1$ and $|\partial_\pi(\pi\sin(\pi x))|\le 1+\pi |x|$. All displayed brackets round outwards.

**Why one conjugate pair is insufficient at six.** In units of $\pi$ there is no feasible tuple in $|x_i|<1/32$. Indeed $F_5=F_4=0$ there since both must be even integers and their absolute row sums are 20 and 60. If $F_3\ne0$, the row $F_3/2-2F_4/3$ has absolute sum 24 and would have magnitude at least one. If $F_3=0$, the row $F_2-F_3/2$ has absolute sum 32 and would have magnitude at least one. Equality in the closed cube is possible, for example at
$$
 x=(-9,-15,15,-15,-9,1,15)/(15\cdot32).
$$
Thus no feasible scalar tuple fits into an open arc of width $\pi/16$ even after common rotation. The convex hull of its phases either contains the origin or has distance at most $\cos(\pi/32)$ from the origin. Otherwise the supporting line at the nearest point would put every phase in such an open arc. Use the weights of the nearest point as sector probabilities in the input test. For the scalar tuple and its conjugate the overlap moduli agree, so **any** mixing ratio gives error at least $2\sin^2(\pi/32)$. Equal mixing at the displayed tuple attains this. The certified four-circuit construction has $U<1-\cos(\pi/32)$, hence strictly improves the best such pair. This comparison concerns conjugate scalar pairs. The lower bound in (1) covers all allowed circuits and all mixtures.
