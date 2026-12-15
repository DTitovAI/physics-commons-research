# A six-producibility obstruction on the open 12 by 12 triangular cluster

Use Pauli units. On sites $(x,y)$ with $0\le x,y<12$ and site number $12x+y$, put a bond in each positive direction $(1,0),(0,1),(1,1)$ whenever the endpoint is present. Write $A$ for adjacency and
$$H=\sum_{\{i,j\}\in E}\boldsymbol{\sigma}_i\cdot\boldsymbol{\sigma}_j$$
for the 385-bond Hamiltonian. This is the open cluster of [Problem 21](https://openrsi.foundation/openrsi-physics/#task-triangular-heisenberg-mps).

**Theorem.** Any convex mixture of pure product states over groups of size at most six has
$$\langle H\rangle\ge-144(1.945)=-280.08.$$
Groups may be disconnected, the partition may change in every term and the amplitudes may be complex. Thus any state below this energy has entanglement depth at least seven. The same computation gives the following one-sided limits. None is claimed to be the optimum over its class.

| largest group | lower bound per spin |
|---:|---:|
|1|−1.500|
|2|−1.760|
|3|−1.830|
|4|−1.925|
|5|−1.930|
|6|−1.945|

The last row applies in particular to every admissible state meeting the task's L1 energy criterion or a better energy, independently of bond dimension, site order, any gates, or symmetry. The supplied state realizes the separation. The representation dimension of an MPS and the largest size of a product factor are different notions.

## 1. Reduction to induced connected graphs

For a partition product write $p_i=\operatorname{tr}(\rho\,\boldsymbol{\sigma}_i)$ and split its blocks into connected components of their induced subgraphs. For such a component $S$ write $H_S,A_S$ for the induced Hamiltonian and adjacency. Set
$$F_d(S,\rho_S)=\langle H_S\rangle-\tfrac12\sum_{i,j\in S}(d I+A_S)_{ij}p_i\cdot p_j.$$
On every edge between distinct components the expectation factorizes, since no such edge lies inside a single original block. Thus
$$\langle H\rangle=\tfrac12\sum_{ij}(dI+A)_{ij}p_i\cdot p_j+\sum_S F_d(S,\rho_S).$$
Use $d=29/10$. The integer Gram test in [groups.py](groups.py) proves $dI+A\succ0$ for this finite lattice. For comparison, $3I+A$ is positive on every finite induced patch by summing the squares of $u_{x,y}+u_{x+1,y}+u_{x+1,y+1}$ over the infinite lattice with zero extension. Each site occurs three times and each edge once. Reducing the diagonal to $29/10$ uses the open boundary and is verified separately.

The first term is nonnegative. Every principal submatrix is positive, so $F_d$ is concave as a function of the component density matrix. It suffices to bound it below on pure states, even when a component is the reduction of an entangled block. A certificate at $d'=3$ is also valid since $F_d-F_{d'}=(d'-d)\sum_i|p_i|^2/2\ge0$. For singletons use $-|p_i|^2\,3/2\ge-1.5$.

## 2. Two copies and a sufficient matrix test

On two identical $k$-spin registers take $P=(I+\mathrm{Swap})/2$, $M=d'I+A_S$ and
$$Q=\tfrac12(H_S\otimes I+I\otimes H_S)+k\lambda I-
 \tfrac12\sum_{i,j=1}^k M_{ij}\sum_{\alpha=x,y,z}\sigma_i^\alpha\otimes\sigma_j^\alpha.$$
On $z=\psi\otimes\psi$ with $\|\psi\|=1$, the expectation is precisely $F_{d'}(S,\psi)+k\lambda$ and $Pz=z$.

Let $U=(\sigma_x)^{\otimes k}$ be the unsigned bit complement. Define $\Gamma(Y)=(I\otimes U)Y^{T_2}(I\otimes U)^T$, using transpose only on the second register. For a product $a\otimes b$, the expectation of $\Gamma(Y)$ equals that of $Y$ on $a\otimes\overline{U^Tb}$. Thus it suffices to exhibit
$$Y\succeq0,\qquad P(Q-\Gamma(Y))P+(I-P)\succeq0.$$
This criterion only needs positivity on identical products. It makes no converse assertion.

The nonzero entries are stored as ordered row-column pairs of equal total Hamming weight. In the computational basis a Pauli dot product gives diagonal $1$ on equal bits and $-1$ on unequal bits, plus a flip of both with coefficient 2 on unequal bits. Both $P$ and $Q$ preserve total weight. In $\Gamma$ the entry with row $(a,b)$ and column $(c,e)$ reads the entry at $(a,\bar e),(c,\bar b)$, with bars denoting bit complement, without any sign factor. This transformation also preserves the equal-weight condition. All matrices are real symmetric, valid over complex vectors. Simultaneous bit complement sends sector $j$ to $2k-j$. Equality of reversed arrays is checked before skipping the second half.

## 3. Finite enumeration and exceptional rings

Starting with a point, adjoin every vacant neighbor, translating the lexicographically least point to zero. Every connected set arises by an ordering of a spanning tree. For each labeled induced graph the verifier inserts the images under **all** vertex permutations. No hash is used to decide isomorphism. For sizes 1 through 6 the counts up to translation are $1,3,11,44,186,814$, giving $1,1,2,4,8,22$ graphs. Enumerating the infinite lattice overcounts shapes that cannot be used, which is harmless.

For sizes 2 through 5 the verifier uses the displayed per-spin costs. For size 6 it uses $\lambda=1.945$ except on the induced six-cycle, where $\lambda=2$. Exactly two of the noncycle representatives use $d'=2.9$, all others including the ring use $3$. The program checks on *every embedding up to translation* that a connected six-vertex all-degree-two shape consists of the six neighbors of a site. The center is in the rectangle by convexity. Because all its neighbors belong to the ring component, it is a singleton component in the product partition. Distinct rings have distinct centers. Charge the ring together with its center once:
$$6(2)+1.5=13.5<7(1.945).$$
This step is specific to the unpunctured board. Summing all bounds now proves the theorem for partition products, and linearity proves it for mixtures.

## 4. How to audit the inequalities

[groups.py](groups.py) generates the auxiliary matrices locally. Alternating reflected spectral and affine projections give proposals. The proposal for $Y$ is rounded to millionths and shifted by $0.0024 I$. The two tests are formed anew using the target $\lambda$, independent of optimizer accuracy. The exact arrays represent matrices in units of $1/4000000$, including the two factors of $1/2$ for the projection. The script never uses a numerically estimated smallest eigenvalue as an acceptance test.

In each sector let $A_0$ denote the signed integer array. A Cholesky factor of $A_0/4000000-0.001 I$ is rounded at scale $10^7$ to $R$. The script checks that
$$25000000 A_0-RR^T$$
is strictly diagonally dominant with positive diagonal in integer arithmetic. This implies positive definiteness. Numerical proposals can vary by platform. Only a complete passing run is evidence. The same test handles the full 144 by 144 one-particle shift.

The largest sector has dimension 924. With entries below $120000000$ in magnitude the sums of squared entries fit unsigned 64-bit arithmetic. The actual row square sums are tested below $10^{17}$, bounding each signed partial dot product by Cauchy-Schwarz. The scaled input, residual and row sums also fit signed 64-bit by the range tests. The [transcript](groups.txt) lists each check, including search iteration counts, with representatives numbered from zero within a size.

## 5. Interpretation

Energy as a witness of multipartite entanglement, including a treatment of two-producible states on the triangular lattice, goes back to [Gühne and Tóth, Section V](https://arxiv.org/pdf/quant-ph/0510186). The proposed result is the finite open-board six-producible threshold with the two-copy certificates and ring accounting. It does not prove a universal limit on MPS energy. Even bond dimension two can sustain entanglement across arbitrarily many sites.

For example, if a state has energy at most $-294.896$, admixture of 5 percent maximally mixed noise gives energy at most $-280.1512$ since $H$ is traceless. This still excludes six-producibility. No noise model beyond this particular mixture is assumed.

## 6. Certified energy of the example

[contract.py](contract.py) contracts the [submitted state](submission/mps.npz) directly. It makes no gauge change. All arrays are checked as real multiples of $1/Q$ for $Q=2^{18}$. The independent calculation is for the exact mathematical state specified by the input tensors. The task checker separately works with a numerically canonicalized state.

For physical slices $A_0,A_1$ at the current site let
$$T_O(M)=\sum_{st}O_{st}A_s M A_t^T.$$
Sweep from right to left. Keep the suffix norm matrix $W$, the suffix Hamiltonian $H_R$ and one open observable $M_{i,O}$ for each suffix site still touching the prefix, with $O=Z,X,J$ and $J=iY$. Transfer old observables and $W$ with $T_I$, and open a new observable with $T_O(W)$. When a bond to $i$ closes, add
$$T_Z(M_{i,Z})+T_X(M_{i,X})-T_J(M_{i,J})$$
to $T_I(H_R)$. This sign accounts for using a real skew matrix twice. Begin with $W=1,H_R=0$, form exactly 385 bonds and divide the final Hamiltonian scalar by the final norm scalar.

Here is the error budget, using operator norms. Let $a$ be the maximum absolute row sum of $\sum_s A_s A_s^T$, checked at every step to be at most 1.01. For any of the four local matrices,
$$\|T_O(M)\|\le a\|M\|$$
by factoring through the row matrix $[A_0\ A_1]$ and $O\otimes M$. The norm and open operators use scale $S=2^{37}$, the Hamiltonian uses $J_0=2^{29}$. Each left or right multiplication is rounded to the nearest grid point, entrywise. With $d$ the maximum of the adjacent bond dimensions, the resulting error per multiplication in matrix norm is at most $d/2$ grid units. The first rounding is amplified by at most $\sqrt{1.01}$ in the second multiplication. A transfer has two terms, so $b=3d$ grid units suffice.

If $e,h$ bound the errors of any norm or open matrix and the accumulated Hamiltonian, both in units of $1/S$, then for $m$ bonds closed in the step and $K=S/J_0$ take
$$e'=\lceil ae\rceil+b,\quad
 h'=\lceil a(h+3me)\rceil+bK+3mb+\lceil dK/2\rceil.$$
The last term converts the sum of new bonds to the Hamiltonian grid. The starting errors vanish. The final denominator is checked positive even at its lower endpoint. Both endpoints of the energy interval are rounded out to millionths in [energy.txt](energy.txt).

The default uses signed 64-bit matrix products. At each multiplication the integer row absolute sum is below $2^{23}$ and the operand entries below $2^{38}$ in magnitude, bounding every partial product sum by $2^{61}$. Division by $Q$ follows each multiplication. At most six bonds close at once. The explicit intermediate bounds keep the sums within signed range. Error radii and final scalar operations use unbounded integers. The optional split implementation decomposes the right operand into two base-65536 pieces, so under classical binary64 multiplication each partial dot product is an integer of magnitude below $2^{45}$ and hence exact. The two paths are compared on the same tensors.

[Sign tests](cross.py) directly compare the two-copy expectations on complex vectors with at most four sites, including a test with an arbitrary weight-preserving matrix. They also enclose the known finite-board energies of alternating stripes and of 72 disjoint nearest-neighbor singlets. These tests diagnose indexing errors. They do not replace the certificates.
