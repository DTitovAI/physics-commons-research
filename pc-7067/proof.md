# A spectral-gap stability criterion using low-energy reduced states on logarithmic regions

**Denis Titov (DTitovAI) · PC-7067**

## 1. Criterion

The [question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7067) concerns the gap after the entire ground sector, counted with multiplicities. It does not require the sector to remain internally degenerate. This distinction matters for the choice of test states below. See [Michalakis and Pytel](https://arxiv.org/abs/1109.1588) for Local-TQO in frustration-free systems and [Fröhlich and Pizzo](https://arxiv.org/abs/1812.02457) for a perturbative approach to gapped chains.

Use the finite periodic systems of the question. In each one put $N=|\Lambda_L|$, $m=m_L$, $A=H_L-E_0(H_L) I\ge0$ and assume $1\le m<\dim\mathcal H_L$. Drop scalar interactions, which have no effect on gaps. Fix $\mu>0$ as in the question. Choose **any fixed** energy density $\delta>0$, as small as desired, and form

$$
 \mathcal K={\bf1}_{[0,\delta N]}(A)\mathcal H_L,\qquad
 r_N=\left\lceil (2/\mu)\log(\max(2,N))\right\rceil .
$$

Use every nonempty subset $X$ of diameter at most $r_N$ in the given metric. All matrices supported on $\mathcal K$ are extended by zero to the full space before taking partial traces. For a pair $R,B$ of positive matrices of trace $m$ on $\mathcal K$, define the following cost solely from their reduced matrices $R_X,B_X$:

$$
 d(R,B)=\min_{t_x\ge0}\left\{\sum_x t_x:
 \sum_{x\in X}t_x\ \ge\ e^{-\mu\,{\rm diam}X}\|R_X-B_X\|_1
 \quad\text{for every such }X\right\}. \tag{1}
$$

Here $\|\cdot\|_1$ is trace norm without a factor $1/2$. Define

* $\mathcal B=\{0\le B\le I_\mathcal K:\operatorname{Tr}B=m\}$, the convex hull of rank-$m$ projections in $\mathcal K$.
* $\mathcal R$ consists of matrices with $m-1$ eigenvalues one, two eigenvalues $1/2$, and the rest zero, on $\mathcal K$. Equivalently choose $m+1$ orthonormal low-energy states and count the last two with half weight.

These are sums of state projectors with occupations. Normalizing by $m$ is possible if both energy differences and marginal distances are rescaled back by $m$. The convex hull description follows by diagonalizing and using that the polytope of occupations in $[0,1]$ of integer sum $m$ has only zero-one vertices.

Define an **unperturbed** number

$$
 c_L(\delta)=
 \min_{R\in\mathcal R}\ \max_{B\in\mathcal B}
 \frac{\operatorname{Tr}(A(R-B))}{1+d(R,B)}, \tag{2}
$$

with value $+\infty$ when $\dim\mathcal K=m$. All data here come from the original low-energy space, its energies and its restrictions to finite regions. For large $N$ the energy difference itself is a sum of fixed-range marginal expectations. Superpositions within $\mathcal K$ are allowed. No path of Hamiltonians, perturbed spectrum or response coefficient occurs in (1)–(2).

**Theorem.** The ground sector is stable in the precise sense of PC-7067 if and only if

$$
                      \liminf_{L\to\infty} c_L(\delta)>0. \tag{3}
$$

It is enough that (3) hold for one fixed $\delta>0$. In that case it holds for every fixed $\delta>0$, possibly with a different constant.

In words, every half-occupied pair at the band edge, in every frame in the chosen energy window, must admit a replacement that lowers the energy by at least a fixed positive amount times one plus the cost (1). For $m=1$ the test is the equal mixture of two orthogonal low-energy vectors and the replacement is an ordinary low-energy density matrix. This criterion is variational. It can involve an exponentially large spectral space and a global optimization over frames. It is not an efficient algorithm, a claim about a fixed total excitation energy, or a local ground-state indistinguishability estimate.

## 2. A finite-dimensional identity

We first work entirely on $\mathcal K$ with $\dim\mathcal K\ge m+1$. For an operator $T$ on that space let $\lambda_j(T)$ be its increasing eigenvalues, and write $\Delta_m(T)=\lambda_{m+1}(T)-\lambda_m(T)$. For Hermitian $T$,

$$
 \tfrac12\Delta_m(T)=
 \min_{R\in\mathcal R}\operatorname{Tr}(TR)
 -\min_{B\in\mathcal B}\operatorname{Tr}(TB). \tag{4}
$$

Indeed the two minima assign the largest occupations to the lowest eigenvalues. This follows by writing the diagonal in an eigenbasis as a doubly stochastic mixing of the occupations and minimizing by rearrangement. The sums cancel through level $m-1$.

In the proof only, let $\mathcal V_\rho$ be all interactions supported on the regions in (1) and satisfying the given weighted per-site budget $\rho$. We work with Hermitian terms, taking Hermitian parts if needed. Let $P$ project onto $\mathcal K$. For a fixed pair the support function is

$$
 \max_{V\in\mathcal V_\rho}\operatorname{Tr}(V(R-B))=\rho\, d(R,B).
$$

To prove this at budget one, allocate nonnegative numbers $w_X=e^{\mu\,{\rm diam}X}\|v_X\|$ with $\sum_{X\ni x}w_X\le1$. For any allocation the optimal local matrices are scaled signs of the reduced differences. The maximum is the packing linear program with coefficients $e^{-\mu\,{\rm diam}X}\|R_X-B_X\|_1$. Its finite linear-program dual is (1). In particular the cost is continuous and may be zero for distinct states.

Taking the minimum over $V$ in (4) commutes with taking the minimum over $R$. At **fixed** $R$, interchange the minimum over $V$ and maximum over $B$ by the finite-dimensional bilinear minimax theorem on compact convex sets (an affine term in either argument is harmless). No convexification of $\mathcal R$ occurs. Symmetry of the budget then gives

$$
 \tfrac12\min_{V\in\mathcal V_\rho}\Delta_m(P(A+V)P|_{\mathcal K})
 =\min_{R\in\mathcal R}\max_{B\in\mathcal B}
       \big[\operatorname{Tr}(A(R-B))-\rho\, d(R,B)\big]. \tag{5}
$$

Thus $c_L(\delta)\ge\rho$ is equivalent to the left-hand minimum gap being at least $2\rho$ (before the factor $1/2$). This proves the finite-window identity. There remain two issues: effects of the discarded energy levels and of interactions on larger regions. A trace error proportional to $m$ would not suffice here.

## 3. Removing the energy cutoff without a rank factor

Write $J=\sup_{L,x}\sum_{X\ni x}\|h_X\|<\infty$ for the original interaction bound. Then $\|A\|\le2JN$. For a full allowed perturbation $V$ of budget $\rho$ put $B'=A+V$. We have

$$
 \|V\|\le\rho N,\qquad
 \|[A,V]\|\le 2\sum_{X\cap Y\ne\varnothing}\|h_X\|\|v_Y\|
 \le 2J\rho N . \tag{6}
$$

Take $\rho\le\delta/16$. If $\lambda_{m+1}(B')\ge\delta N/4$, the full gap is at least $(\delta/4-\rho)N$ since $\lambda_m(B')\le\rho N$ by trial on the old ground sector. The compressed gap, when defined, satisfies the same bound by interlacing and the same trial. If $\dim\mathcal K=m$, the high-level case necessarily applies by the norm bound on $V$.

In the remaining case let $Q_j$ be a projection onto the first $j$ eigenvectors of $B'$ for $j=m$ or $m+1$. A subspace at a tie may be chosen arbitrarily inside that eigenspace. We claim

$$
 \|(I-P)Q_j\|\le C/N,\qquad
 0\le\lambda_j(P B'P|_{\mathcal K})-\lambda_j(B')\le C'/N. \tag{7}
$$

The constants may depend on $J,\delta$ and the common budget bound but are independent of dimension and $m$.

Choose a fixed smooth function $f$ equal to zero below $\delta/2$ and one above $\delta$, with smooth compactly supported derivative, and set $F=f(A/N)$. Fourier inversion of $f'$ and integration yield

$$
 \|[B',F]\|\le \frac{\|\widehat {f'}\|_{L^1}}{2\pi N}\|[V,A]\|=O(1).
$$

Indeed write $f(s)-f(0)$ using $(e^{its}-1)/(it)$ and bound the commutator of the unitary by $|t|\|[V,A]\|/N$. Let $P_h={\bf1}_{[\delta N/2,\infty)}(A)$ and $X=FQ_j$ as a map into the high space. Since $P_h F=F$, this map satisfies

$$
 (P_h B' P_h)X-X(Q_j B' Q_j)=P_h[B',F]Q_j
$$

on the respective ranges. The left coefficient is bounded below by $(\delta/2-\rho)N$ and the right one above by $\delta N/4$. Their separation is at least $3\delta N/16$. The inverse on operators costs at most the reciprocal separation in operator norm: for $CX-XD=Y$, integrate $e^{-tC}Y e^{tD}$ from zero to infinity. Thus $\|FQ_j\|=O(1/N)$, and $(I-P)F=I-P$ proves the first estimate.

For a unit vector $\psi\in\operatorname{ran}Q_j$ write $\zeta=(I-P)\psi$, $a_j=\|(I-P)Q_j\|$. Because $B'$ preserves this subspace,

$$
 |\langle\zeta,B'\psi\rangle|
   =|\langle\zeta,(I-P)B'\psi\rangle|
   \le a_j^2\|B'\|.
$$

The Rayleigh quotient of $P\psi$ is therefore at most
$\lambda_j(B')+4 a_j^2\|B'\|/(1-a_j^2)$. Here $\|B'\|\le(2J+\rho)N$. For large $N$ projection is injective on the trial space. Min–max on the projected $j$-dimensional space and interlacing prove (7). In this case the two gaps differ by $O(1/N)$, uniformly. This is why the restriction to an arbitrarily low fixed energy **density** is permissible even at growing ground-sector rank.

## 4. Proof of the equivalence

Discarding all terms of diameter greater than $r_N$ costs at most
$\rho N e^{-\mu r_N}\le\rho/N$ in operator norm by summing the site budgets. Hence the full gap changes by at most $2\rho/N$. This estimate uses no bound on how many large subsets there are.

Suppose the stability assertion holds with parameters $\varepsilon,g>0$. Choose $0<\rho\le\min(\varepsilon,g/4,\delta/16)$. In particular every range-truncated perturbation at that budget has full gap at least $g$. By Section 3 the compressed gap is either extensive or at least $g-O(1/N)$, hence at least $2\rho$ for all large $N$. Equation (5) gives $c_L(\delta)\ge\rho$, including the empty-test convention.

Conversely suppose (3) holds and take $0<\rho<\min(\delta/16,\liminf c_L(\delta))$. By (5) every truncated interaction of budget $\rho$ gives a compressed gap at least $2\rho$ when the test set is nonempty. Section 3 gives a full gap either extensive or at least $2\rho-O(1/N)$, and handles the empty case. Restoring the large regions costs at most $2\rho/N$ in gap. For all large $N$ the resulting gap is at least $\rho$. Replacing $V$ by $tV$ for $0\le t\le1$ preserves the budget. This proves exactly the stated stability with a common choice of the two constants if desired.

## 5. A frustrated example and the normalization

On a periodic Ising chain put $d_i=(1-Z_iZ_{i+1})/2$ and

$$
 A=\sum_i d_i-\alpha\sum_i(1-Z_iZ_{i+2})/2,\qquad 0<\alpha<1/2 .
$$

The nearest and next-nearest terms favor incompatible orders. The number of next-nearest disagreements is at most twice the wall count, so for $N\ge5$ the two aligned configurations span the ground sector and the gap is $\Delta=2(1-2\alpha)$. Reversing two consecutive spins from the all-up configuration realizes it.

Take $R$ with occupation one on all up, half on all down, half on that two-spin reversal. It is allowed for all sufficiently large $N$ at any fixed $\delta>0$. Write $b_-$ for the all-down diagonal of $B\in\mathcal B$. Since the all-up occupation is at most one, $\operatorname{Tr}(AB)\ge\Delta(1-b_-)$. The down-spin number $N_-$ satisfies

$$
 N b_-\le\operatorname{Tr}(N_- B)
 \le\operatorname{Tr}(N_- R)+d(R,B)=N/2+1+d(R,B).
$$

The middle estimate follows just from the singleton constraints in (1), since each down-spin projector has norm one. Therefore $\operatorname{Tr}(A(R-B))\le\Delta(b_--1/2)\le\Delta(1+d(R,B))/N$. In particular $c_L(\delta)\le\Delta/N$ and this uniformly gapped frustrated family is unstable in the sense of the question. The argument used only unperturbed data, including for nondiagonal replacements.

For a simple factor check, a single two-level site of gap $h$ with the entire space retained has $m=1$ and $R=I/2$. The best replacement in (2) is the ground state and $c=h/4$: writing $t=1/2-B_{22}$, the numerator is $ht$ and $d\ge2|t|$, with equality for diagonal $B$. Directly the worst gap at budget $\rho$ is $\max(0,h-2\rho)$, in agreement with (5).

## 6. Scope and reproduction

The new condition only involves the original energy window and marginals of diameter at most $O(\log N)$. It uses the convex set of allowed replacements as a whole. It makes no claim that individual diagonal reduced states in one eigenbasis suffice, or that the criterion can be checked from a fixed list of small patches. No frustration-free or local-subsystem-gap assumption is used. The proof applies to arbitrary fixed local dimension and to unbounded $m_L$ short of the entire space.

The [finite checks](verify.py) enumerate the frustrated chain, test the half-occupation identity, the marginal cost against an independently computed packing value on small regions, and compression of low levels in noncommuting examples. These are implementation checks. Equations (1)–(7) and the two implications above are the argument for all sizes.
