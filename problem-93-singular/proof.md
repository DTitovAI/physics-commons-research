# Two bounds for a single-pattern controlled sign with three helpers

Denis Titov · Independent researcher · [Problem 93](https://openrsi.foundation/openrsi-physics/#task-frontier-lo-cz-3photons)

## Claims

Write the retained one-particle map in data and helper blocks
$$
 M=\begin{pmatrix}T&H\\ C&D\end{pmatrix},\qquad M^\dagger M\preceq I,
$$
with four data rails and three helper inputs and clicks. One photon in each helper input, one in each qubit, all other inputs vacuum. Exactly one count in each of the three designated herald outputs, with vacuum on all other non-data outputs, must induce $g\,\mathrm{CZ}$ with no data leakage. Thus all ten data occupations per input are constrained, including bunched outputs. Set $P=|g|^2$. Any vacuum extension is allowed.

1. **Unrestricted bound.** $P\le1/5$. The public proof in [Qiwei Du, #807](https://github.com/OpenRSI-Foundation/physics-commons/issues/807) gives $2/9$. We keep its Bell input and its occupation constraints. A trace estimate and a penalty for triple occupation give the improvement. [Du's prior-work notes](https://github.com/da-qing-wa/physics-commons-problem93/blob/57915b22e3cf3a912a616ce0807a88041b374e61/prior_work.md) also report an unpublished $47/400$ bound from an earlier benchmark run. That number is smaller than $1/5$. We have not verified its proof and do not claim a best unrestricted bound.
2. **Exclusion by the two largest singular values.** Let $s\ge t$ be the two largest singular values of $D$. If $st\le1/4$, then
$$
 P\le(4385/16384)^2=19228225/268435456<2/27.
$$
This covers general complex blocks in this range, including dense full-rank blocks and every rank-one block. We also give a test for an individual circuit using the second singular value of its one-data-photon transformation. This uses the whole logical map. It does not follow merely from obtaining one entangled output.

Both proofs are partial. Outside the exclusion range the gap to [Knill's $2/27$](https://arxiv.org/abs/quant-ph/0110144) with a bypassed third photon remains. [Uskov et al.](https://arxiv.org/abs/0808.1926) report numerical optimization with additional resources.

## 1. Bell input and trace cost

Write $\Gamma_k$ for restriction of the $k$-fold tensor power to symmetric tensors. For the input with each logical photon in its normalized plus mode, let $G=[X;Y]$ consist of those two input columns and the three occupied helper columns of the optical map, with data rows $X$ and click rows $Y$. These are five orthonormal input directions before the contraction. On five modes set
$$
 u=\sum_{i<j}\operatorname{per}(Y_{:,\{i,j\}^c})\,|1_i1_j\rangle.
$$
Choosing which two input photons reach data outputs in the creation polynomial gives
$$
 \Gamma_2(X)u=g\,B,\qquad B=\mathrm{CZ}|++\rangle .
$$
The same identity includes repeated data rows with the usual normalized Fock factors. In the convention $|\beta\rangle=\tfrac12\sum_{ij}\beta_{ij}a_i^\dagger a_j^\dagger|0\rangle$, with symmetric $\beta$, the norm squared is $\|\beta\|_F^2/2$. The matrix of $B$ is $U/\sqrt2$ with $U$ symmetric unitary (its two off-diagonal blocks are the normalized two-by-two Hadamard). These reductions are from [Du's proof, Steps 1–2](https://github.com/da-qing-wa/physics-commons-problem93/blob/57915b22e3cf3a912a616ce0807a88041b374e61/proof.md).

Take $g\ne0$. Then $R=XX^\dagger$ is invertible by the rank of $B$. Since $R^{-1/2}X$ is a coisometry,
$$
 \|u\|^2\ \ge\ \tfrac P4\operatorname{tr}(R^{-1}U\overline{R^{-1}}U^\dagger).
$$
Set $R^{-1}=I+F$, where $F\succeq0$. The trace of $FU\bar F U^\dagger$ is nonnegative, so this lower bound is at least $P(1+\operatorname{tr}F/2)$. Let the eigenvalues of $YY^\dagger$ be $\lambda_1\ge a\ge b$. From $X^\dagger X\preceq I-Y^\dagger Y$, the eigenvalues of $R$ in decreasing order are bounded individually by $1,1,1-b,1-a$. In particular $a<1$. This proves the trace cost
$$
 \|u\|^2\ \ge\ \frac P2\left(\frac1{1-a}+\frac1{1-b}\right). \tag{1}
$$

## 2. Retaining the collision restriction

The coefficients of $u$, up to conjugation and the pair-to-complement bijection, are the collision-free part of $f=\Gamma_3(Y^\dagger)|111\rangle$. In the five-mode input space denote by $\Pi$ the projection onto occupations with three distinct indices. For a top right singular vector $v$ of $Y$, set $e=|3_v\rangle$. Then
$$
 \|\Pi e\|^2=6\sum_{i<j<k}|v_i v_j v_k|^2\le 12/25.
$$
The maximum occurs at five equal probabilities by elementary symmetric mean inequality, or by averaging unequal pairs. For $k\ge0$ use Cauchy-Schwarz with the weight $W=I+k|e\rangle\langle e|$ on unit vectors in the range of $\Pi$. Thus
$$
 \|u\|^2=\|\Pi f\|^2\le (1+12k/25)\langle f|W^{-1}|f\rangle .
$$
Let $w_{ijl}$ be the occupation probabilities of $|111\rangle$ in the corresponding **left** singular basis of $Y$, with $i+j+l=3$. The singular expansion of the symmetric cube gives
$$
 \|u\|^2\le (1+12k/25)
 \left(\sum_{i+j+l=3}w_{ijl}a^j b^l-\frac{k}{1+k}w_{300}\right)=:V_k. \tag{2}
$$
Here we increased $\lambda_1$ to one **after** weighting the $300$ contribution by $1/(1+k)$. No initial state or detection pattern has been replaced by a rotated occupation.

The constraints used on $w$ are precisely the following ones from #807. For each of the three coordinates $n$,
$$
 w\ge0,\qquad \mathbb E n=1,\qquad
 \Pr(n=3)\le2/9,\qquad \mathbb E[n(n-1)]\le4/3.
$$
The three means imply unit mass. For a unit mode with intensities $q_h$ on the three clicks, the mean is one, triple probability is $6q_1q_2q_3$, and second factorial moment is $4\sum_{h<j}q_hq_j$ by two annihilations. This proves all the constraints.

## 3. Exact compact certificate

For all these weights, $0\le b\le a\le1$, the certificate verifies
$$
 (2-a-b)/5-2(1-a)(1-b)V_k\ge0 \tag{3}
$$
with $k=1/3$ on $[0,3/8]$ and $k=1/7$ on $[3/8,1]$, choosing by $a$. Combining (1)–(3) proves $P\le1/5$.

[check.py](check.py) uses only integer and rational arithmetic.

* The means have rank three. Before adding the six caps the vertices have at most three positive entries. Enumerate every independent triple by Cramer's rule, allowing zero coefficients. A linearly independent smaller support extends to such a triple. For each additional half-space, keep feasible vertices and intersect edges with the cutting plane. Every crossing edge shares at least six active previous inequalities since the dimension is seven. The program considers **all** crossing pairs passing this necessary count, then tests rank of the active equations on the positive support by exact elimination. This retains all vertices. There are 78.
* The polynomial in (3) is affine in the weights. At each vertex substitute $b=a x$. The degrees in $a,x$ are at most $5,4$. On an interval $[L,R]$, the degree-$n$ Bernstein coefficient of $z^j$ at index $i$ is
$$
 \sum_h\frac{\binom ih\binom{n-i}{j-h}}{\binom nj} L^{j-h}R^h,
$$
by expanding $((1-t)L+tR)^j$ and elevating degree. Take products on rectangles. All basis functions are nonnegative. When necessary bisect by averaging adjacent coefficients, alternating axes. Each table has one common positive scale, so averaging can be replaced by addition with the power-of-two adjustment used in the code.
* The two intervals require 78 and 92 terminal rectangles summed over the vertices, with maximum bisection depth four. This is a continuum certificate. [checks.txt](checks.txt) gives the output.
## 4. A two-dimensional witness from the exact gate

Let $S$ be the four-by-four one-data-photon map with the same helpers and clicks. It includes transitions between the qubits. We claim
$$
                 |g|\le \sigma_2(S). \tag{4}
$$
The singular values are in decreasing order. The existence of a missing output direction is used in [Chen, #787](https://github.com/OpenRSI-Foundation/physics-commons/issues/787) and related two-helper work. Here a singular-value comparison avoids division by any permanent.

Use row covectors to define annihilation. For $v=(a,b)$ on the two rail pairs, the annihilation on the logical input is
$$
 K_v(x\otimes y)=((b y)x,(a x)y).
$$
Its singular values are $\|v\|,\|a\|,\|b\|,0$ in some order, as seen in local bases aligned with $a,b$. Choose any unit $v$ with $vH=0$ (there are four data outputs and only three helper inputs), and put $w=vT=(c,d)$, so $\|w\|\le1$. Differentiating the output polynomial in this direction commutes with extracting the three-click coefficient, and differentiates no helper factor. Exactness including zero leakage therefore gives
$$
                   S K_w=g K_v\,\mathrm{CZ}. \tag{5}
$$

If one part of $v$ vanishes, (5) has two singular values $|g|$ on its right, proving (4) by $\|K_w\|\le1$. Otherwise apply $v$ to (5) again. Since $vS=(\operatorname{per}D)w$, obtained by contracting the only output photon, this gives, writing $\delta=\operatorname{per}D$,
$$
 \delta c_i d_j=g(-1)^{ij}a_i b_j \qquad(i,j\in\{0,1\}). \tag{6}
$$
The factors of two from annihilating twice cancel. A mixed $v$ thus forces $\delta\ne0$, and $c,d$ have exactly the supports of $a,b$, respectively. The left-hand table has rank one, so one of $a,b$ has singleton support by the determinant of the sign table. Interchanging the qubits if needed, take $a$ supported at $i$. On the opposite rail $i'$ equation (5) reads $d_j S e_{i'}=g(-1)^{i'j}b_j e_{i'}$, where $e_{i'}$ is the corresponding one-photon rail. If both $b_j$ were nonzero, the two ratios $d_j/b_j$ from (6) would give opposite answers. Thus $b,d$ are supported on the same singleton $j$.

On the three logical inputs $ij,ij',i'j$ the nonzero columns of $K_w$ are orthogonal, of lengths $\|w\|,\|c\|,\|d\|$. The corresponding images under $S$ are orthogonal by (5), of lengths $|g|,|g|\|a\|,|g|\|b\|$. The first gain is at least $|g|$. At least one of the other two is also at least $|g|$ since $\|a\|^2+\|b\|^2=1\ge\|w\|^2$. This proves (4) by the two-dimensional minimum gain characterization. The argument avoids any comparison of individual singular-value ratios in unmatched bases.
## 5. An independent obstruction from the helper block

Set $\delta=\operatorname{per}D$. Let $P_2(D)$ be the matrix of $\Gamma_2(D)$ between distinct pairs, indexed by the **omitted** coordinate on each side. Its entries are two-by-two permanents with corresponding rows and columns deleted. By the two possibilities for the data photon,
$$
 S=\delta T+H P_2(D)^T C. \tag{7}
$$
The transpose is ordinary. All bounds below are for operator norms on complex spaces. The Gram constraint on one fixed passive map, also used in [PC-1555, #376](https://github.com/OpenRSI-Foundation/physics-commons/issues/376), applies on both sides: $T^\dagger T+C^\dagger C\preceq I$ and $TT^\dagger+HH^\dagger\preceq I$.

Suppose $s>0$ and choose matched unit left and right singular vectors $u,v$ for the largest singular value $s$ of $D$. Write $p_u=\min_i |u_i|^2$, $p_v=\min_i |v_i|^2$. Define, for $0\le p\le1/3$,
$$
\begin{aligned}
 E_2(p)&=(1-p)(1+3p)/4,\quad E_3(p)=p(1-p)^2/4,\\
 A_p(s,t)&=s t^2+2 E_2(p)t(s-t)^2+6 E_3(p)(s-t)^3,\\
 B_p(s,t)&=s t-2p\,t(s-t).
\end{aligned}
$$
These functions yield the pointwise test
$$
 |g|\le\max_{0\le w\le1}
 \left[
 w\sqrt{A_{p_u}A_{p_v}}+(1-w^2)\sqrt{B_{p_u}B_{p_v}}
 \right]. \tag{8}
$$
The implicit arguments are $s,t$. For $s=0$, (7) already vanishes.

**Three-photon term.** Expand the permanent as a matrix element of the symmetric cube in its singular bases. Cauchy-Schwarz with the singular products as weights bounds $|\delta|$ by the geometric mean of the two diagonal budgets. Replace both subordinate singular values by $t$. On the input or output side the budget is then $\mathbb E s^n t^{3-n}$ for the occupation $n$ of the chosen top mode in $|111\rangle$. Its mean is one, its second binomial moment is $2e_2$, and the triple probability is $6e_3$, with $e_j$ the elementary symmetric functions of the three mode intensities. Expanding about $t$ gives $st^2+2e_2 t(s-t)^2+6 e_3(s-t)^3$. With one intensity equal to $p$, both $e_2,e_3$ are maximized by the remaining two being equal. These maxima are $E_2,E_3$. Thus $|\delta|\le\sqrt{A_{p_u}A_{p_v}}$.

**Two-photon term.** Remove the single term $s^2 |2_u\rangle\langle2_v|$ of the full symmetric square, then compress to the distinct pairs. This removes a matrix of rank at most one from $P_2(D)$. In the remainder, singular products for exactly one top-mode photon are at most $st$ and those with none at most $t^2$. For any unit vector in the distinct-pair subspace the squared projection on the exactly-one-top-mode subspace is at most $1-2p$. Indeed every unit vector of the latter is a top photon and one photon in a unit vector $x$ perpendicular to the top mode. Its bunched weight is $2\sum_i |u_i x_i|^2\ge2p$ on the left, and likewise for $v$ on the right. The two directions of the projection between subspaces have the same norm by adjunction. Cauchy-Schwarz in the remaining singular expansion therefore bounds the compressed remainder norm by the geometric mean of
$$
 st(1-2p)+2p t^2=B_p(s,t)
$$
on the two sides. Treating a repeated singular value this way only requires a choice of one matched pair of top vectors.

**Putting the terms together.** Subtract the rank-at-most-one contribution in (7); the norm of the remaining matrix bounds $\sigma_2(S)$ by the minimax principle. For unit input $x$ and unit test vector $y$ put $w=|y^\dagger T x|$. The two Gram constraints imply $\|Cx\|,\|H^\dagger y\|\le\sqrt{1-w^2}$. Insert these bounds and (4) to get (8). The trade-off between the direct and exchanged paths is essential here.

## 6. Uniform estimate on $st\le1/4$

By the arithmetic-geometric mean inequality in (8) it suffices to bound
$$
                       w A_p(s,t)+(1-w^2) B_p(s,t)
$$
for one $p$ at a time. At fixed $s$ both budgets increase weakly in $t\le s$: $A_p$ is the expectation above with intensities $p,(1-p)/2,(1-p)/2$, and $B_p=(1-2p)st+2pt^2$. For $s\le1/2$ use $s=t=1/2$. For $s\in[1/2,1]$ use $t=1/(4s)$. Then $A_p$ is a nonnegative combination of powers $s^{2n-3}$ for $0\le n\le3$, all convex on this interval. $B_p$ is a constant plus a nonnegative multiple of $1/s^2$. Hence the endpoints suffice.

At $s=t=1/2$, the bound is $w/8+(1-w^2)/4\le17/64$. At $s=1,t=1/4$ set
$$
 A=(17+99p-189p^2+81p^3)/128,\qquad B=(2-3p)/8,
 \qquad L=4385/16384.
$$
Here $B>0$ and $A^2\le4B(L-B)$. Indeed for $x=3p,y=1-x$ the coefficients of $2\cdot729\cdot16384\,[4B(L-B)-A^2]$ in $x^j y^{6-j}$ in increasing $j$ are
$$
 (0,1139427,3657393,5107374,3840372,1474767,210681).
$$
Completing the square shows $Aw+B(1-w^2)\le L$. This proves the second claim. The endpoint polynomial and final rational comparisons are also verified by [Frontier.lean](Frontier.lean).

## Relation to earlier work and limitations

The dual-rail polynomial and missing-direction approach is related to [Bo Chen, #787](https://github.com/OpenRSI-Foundation/physics-commons/issues/787). That work bounds all monomial $D$, including ones with $st>1/4$. Our test does not require a zero pattern or any isolated rail. For instance $D=F_3\operatorname{diag}(1,1/4,1/8)F_3^\dagger$ for the unitary Fourier matrix has all entries nonzero and lies on our boundary. This illustrates the tested matrix class, without asserting that such a block implements a gate. The earlier [#433](https://github.com/OpenRSI-Foundation/physics-commons/issues/433) treated near-bypass approximation, separate arms, and a bound in terms of $H$. Equation (4) concerns the *heralded* one-data-photon map. The spectral exclusions here are sufficient tests. A violation of their hypotheses gives no construction.

Neither the exact arithmetic in Section 3 nor the auxiliary Lean check implements the official universal theorem. No optimality at $2/27$, new circuit, checker score, or external verification is claimed.
