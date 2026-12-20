# Exact late-time memory after all the old scar eigenvectors leak

Denis Titov · Independent researcher · [PC-13957](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13957)

## 1. Statement and meaning of thermal

There is a connected periodic interacting qubit chain and **one fixed** bounded-range perturbation direction $V$ for which the following statements hold for every real $g\ne0$, including arbitrarily small fixed $g$.

* The original permutation-symmetric tower has no nonzero invariant subspace left under $H(g)$. The prepared product state leaks with squared matrix element $8g^2L/9$ outside the tower.
* An old tower level at energy 4 has a nonzero matrix element of $V$ to an orthogonal eigenstate of $H(0)$ at energy zero. The latter has the infinite-temperature marginal on every fixed interval up to exponentially small errors. This holds for a simultaneous energy and cell-momentum eigenvector. A density-one set of bulk eigenvectors in that basis is locally thermal as well.
* A bounded local observable in the same preparation has expectation $-\cos(2\sqrt{1+g^2}\,t)$, with equilibrium value zero. This identity already holds at finite size.

This gives an existence answer under local eigenstate thermality and literal nonzero coupling as in the question. The exactly solvable feature is a **different** tower. The result allows fine tuning, gives no lower bound on a continuum bath spectral density, and does not establish generic stability or strong ETH of the rest of the chain. The individual thermal matrix element exhibited below is exponentially small. The distinction between that element and the extensive total leakage matters.

## 2. Chain

Use $m\ge4$ even cells $(a_j,b_j,c_j)$ in that order, periodic, $L=3m=2N$. Use $Z|0\rangle=|0\rangle$, $Y|0\rangle=i|1\rangle$. On an ordered triple put $h=i(C-C^\dagger)$, where $C$ cycles the three weight-one words $100\to010\to001\to100$ and vanishes on the other words. Put

$$
D=\sum_j(4 h_{a_j b_j c_j}+h_{a_j b_j c_{j-1}}),\quad
F=\sum_i Y_i,\quad H_0=F+D,
$$
$$
K=\sum_j(Z_{a_j} Z_{b_j}+Z_{c_j}),\qquad
V=\sum_j(X_{a_j} Z_{b_j}+Z_{a_j} X_{b_j}+X_{c_j}),\qquad H(g)=H_0+gV.
$$

Every term has fixed norm and range. The two types of overlapping triangles connect successive cells. The interaction is genuinely active. For instance on the symmetric weight-two sum, the weight-one amplitudes after $V$ differ for a dimer site and a single site. The triple currents act with the same orientation on that difference in both incident triangles.

Let $P$ project onto the full symmetric subspace $S$. Then $DP=0$, since the conditional three amplitudes on weight one coincide. On $S$, $F$ has the nondegenerate ladder $-L,-L+2,\ldots,L$, with symmetric Dicke eigenvectors in the $Y$ basis. Any vector in $S$ has Schmidt rank at most $L+1$ on a cut. Every two sites have zero singlet probability, far from the value $1/4$ at the spectral center.

The tower even lies strictly between the spectral extremes at extensive distances. Use in each cell a weight-one $h$ eigenvector with eigenvalue $\pm\sqrt3$. The field expectation is zero and the cross-cell contribution has magnitude at most $m\sqrt3$, giving trial energies beyond $\pm3m$ on the respective sides. Below we certify a thermal bulk about energy density zero, including the part of the ladder carrying asymptotically all the prepared weight in any fixed energy-density neighborhood of zero.

## 3. Why oscillations remain

Let $\theta=\arctan g$, $r=\sqrt{1+g^2}$ and $U=\exp(i\theta K/2)$. On either kind of triangle the two relevant terms of $K$ sum to zero on each of the three weight-one configurations. All other terms commute with that triangle. Thus $[D,K]=0$. Each $Y_i$ anticommutes with its unique incident summand $K_i$ of $K$ and $iK_iY_i$ is the corresponding term of $V$. Consequently

$$
 H(g)=U(r F+D)U^\dagger .
$$

The moving invariant tower is $US$. Choose $\psi=|1\rangle^{\otimes L}\in S$, an eigenvector of $K$. Up to a phase its evolution is exactly

$$
 U(-\sin(rt)|0\rangle+\cos(rt)|1\rangle)^{\otimes L}.
$$

Hence $\langle X_{c_1}\rangle_t=-\cos\theta\sin(2rt)$. Take the local observable $O_g=i[H(g),X_{c_1}]/2$. Its support and norm are bounded independently of $L$ at fixed $g$. Any stationary equilibrium, including one matching additional conserved densities, gives this commutator expectation zero. Direct differentiation gives

$$
  \langle O_g\rangle_t=-\cos(2rt).
$$

The initial discrepancy is $-1$ and the limsup of the absolute discrepancy after the prescribed thermodynamic limit is 1. In fact $Z_{c_1}$ itself has the same trace along the orbit. The preparation has mean energy zero and variance $r^2L$ under $H(g)$.

## 4. No old invariant subspace

On $\psi$ the one-hole amplitudes of $V$ are $(-1,-1,+1)$ per cell. Removing their mean gives $\|(1-P)H(g)\psi\|^2=8g^2L/9$.

More generally let a symmetric vector have amplitude $d_j$ on each individual weight-$j$ string. At an output word of weight $s$ with $b$ doubly occupied dimers and $p$ singly occupied dimers, the amplitude after $V$ is

$$
 (s-4b)d_{s-1}+(L-s-2p)d_{s+1}.
$$

An old vector going back into $S$ under $H(g)$ requires this expression to depend only on $s$. Compare a full dimer against two occupied single sites, with the unused sites among these four empty and all other bits unchanged. This kills $d_{s-1}$ for $2\le s\le L-2$. Comparing a singly occupied dimer against one occupied single site on three otherwise empty positions kills $d_{s+1}$ for $1\le s\le L-2$. Finally compare a single hole on a dimer against one on a single site at $s=L-1$. Since $d_{L-2}=0$, this kills $d_L$. Only $|0\rangle^{\otimes L}$ remains and the field takes it to a nonzero one-flip vector with coefficient $i+g$. Thus there is no eigenvector of $H(g)$ in $S$. A nonzero invariant subspace in finite dimension would contain one. Each old Dicke eigenvector leaks, including the center.

## 5. A thermal eigenstate actually reached by the perturbation

Use the antipodal-pair device of [Chiba and Yoneta, Theorem 1](https://arxiv.org/abs/2403.12330). Form

$$
 B=2^{-N/2}\sum_{x\in\{0,1\}^N}|x\rangle|x\rangle.
$$

Each term of $H_0$ has its transpose with a minus sign at the antipode. Transposing through the Bell pairs therefore gives $H_0 B=0$. This works also across the seam, since the term occupies at most one end of each pair. Intervals of size at most $N$ have the maximally mixed marginal. The state is invariant under cell translation.

The projection away from the old tower is essential. For the formal column $u=(a,b)^t$, put $q=a^2+b^2$, $x=2ab$, $z=a^2-b^2$. Then $\langle B|u^{\otimes L}\rangle=2^{-N/2}q^N$. In $Y$ coordinates $u=s|+y\rangle+t|-y\rangle$, $q=2st$. Thus $PB$ is a multiple of the energy-zero Dicke vector and

$$
 \|PB\|^2=2^N/\binom{2N}{N}.
$$

Since $P$ reduces $H_0$, $\chi=(1-P)B/\sqrt{1-\|PB\|^2}$ is a zero-energy momentum-zero eigenstate orthogonal to the whole old tower. On any interval of size at most $N$ its trace-norm error from infinite temperature is at most $2\|PB\|$, by pure-state trace distance and contraction. Its half-chain entropy is extensive. For example its difference from $N\log 2$ is bounded by $\|PB\| N\log 2$ plus the binary entropy of $\|PB\|$, by the entropy continuity bound.

For a term $X_iZ_j$ at distinct non-antipodal sites, the contraction against $B$ on $u^{\otimes L}$ is $2^{-N/2}xzq^{N-2}$. At antipodes it is zero since $u^t X Z u=0$. Inserting $P$ on the left of $V$ averages over site permutations on this symmetric input. The antipodal fraction is $1/(L-1)$ and single-site contractions are unchanged. Therefore

$$
 \langle B|(1-P)V|u^{\otimes L}\rangle
 =2^{-N/2}\frac{2m}{L-1}\,xzq^{N-2}.
$$

Here $xz=i(s^4-t^4)$, giving a nonzero coefficient at $s^{N+2}t^{N-2}$. In particular for the normalized energy-4 Dicke vector $D_4$,

$$
 |\langle\chi|V|D_4\rangle|=
 \frac{2m\,2^{N/2-2}}{(L-1)\sqrt{(1-2^N/\binom{2N}{N})\binom{2N}{N+2}}}.
$$

The initial state has nonzero weight on this level. This is a transition between different energies, within the same cell momentum. Degeneracy at energy zero does not require rotating a scar into the witness. The witness has explicitly removed that component. No assertion about a golden-rule decay rate is needed.

### Bulk check

Take the window $|E|\le L^{2/3}$ and a simultaneous eigenbasis of $H_0$ and cell translation, including the above vectors. The normalized trace of $H_0^2$ is $O(L)$ by tracelessness and bounded overlap. Thus this window contains a fraction $1-O(L^{-1/3})$ of the Hilbert dimension. A fixed local traceless test $A$ has the same diagonal as its cell translation average $\bar A$ in this basis. The normalized trace of $\bar A^\dagger\bar A$ is $O(1/L)$, again by disjoint-support factorization. The mean squared diagonal error in the window is $O(1/L)$. Applying a finite local operator basis gives convergence in trace norm in density for every fixed interval.

The same argument works **within cell momentum zero**. Inserting the momentum projector costs a factor $1/m$ on the identity translation. For every nonidentity shift by $j$ cells the permutation has $3\gcd(m,j)\le L/2$ cycles. Against any bounded product on a fixed number of sites its trace is $O(2^{L/2})$, by expanding in Pauli strings and taking the two-dimensional trace around each cycle. Polynomially many such terms remain negligible. The projected dimension is asymptotic to $2^L/m$ and the two normalized second-moment estimates survive. This certifies weak diagonal ETH near the prepared density in the relevant translation sector. It does not imply dynamical chaos, or ETH in every possible finer sector.

## 6. Structural test and limits

A useful sufficient mechanism is an invariant orbit with a nonzero *net local weight* at a surviving energy difference, even if no old eigenvector remains. For clarity, at finite volume group the matrix elements as

$$
 \mu_L=\sum_{E,E'}\langle\psi|\Pi_E O\Pi_{E'}|\psi\rangle\,\delta_{E-E'}
           -\langle O\rangle_{\rm eq}\delta_0
$$

using the perturbed spectral projectors. If these complex measures have uniformly bounded variation and converge against bounded continuous tests to $\mu$, the fixed-time limit is its Fourier transform. In this class decay is equivalent to the positive-time Rajchman property of the centered measure. A nonzero atom rules decay out by averaging the transform against its opposite phase on $[0,T]$ and applying dominated convergence. An integrable density implies decay. In the atom-plus-integrable-density class absence of atoms is therefore necessary and sufficient. For a singular continuous part absence alone need not ensure decay. No uniform total variation bound for general many-body preparations is assumed here.

For the constructed observable the two weights are exactly $-1/2$ at $\pm2r$ for every allowed length. The moving tower is responsible for these weights. The chain exemplifies survival after old-tower mixing even with an extensive initial escape matrix element. Generic sustained coupling to a thermal continuum, excluding *all* new protected orbits, is a stronger question than the existence test treated here.

### A version that does not assume a limiting measure

For general local chains one can still test the weighted gaps in fixed frequency bands, without interchanging the two limits. Here is a precise spectral criterion. Take a nonnegative Schwartz function $k$ of integral one with $\widehat k$ supported in $[-1,1]$, e.g. normalize the squared modulus of the inverse Fourier transform of a smooth bump in $(-1/2,1/2)$. Use $\widehat k(v)=\int e^{-ivu}k(u)\,du$. Write $f_L(t)$ for the centered expectation and $f(t)$ for its fixed-time limit at $t\ge0$. For integers $R\ge1$ compute
$$
 d_R=\limsup_{n\to\infty}\limsup_{L\to\infty}
 \left|\int_{[-R,R]} e^{in\omega/R}\widehat k(\omega/R)\,d\mu_L(\omega)\right|.
$$
Then persistence is equivalent to $d_R>0$ for some finite $R$. Moreover, with $C=\sup_L\|[H_L,O_L]\|$ and $K_1=\int |u|k(u)\,du$,
$$
 d_R\ \le\ \limsup_{t\to\infty}|f(t)|\ \le\
 d_R+C(1+K_1)/R .
$$

Indeed the filtered sum equals $\int k(u)f_L((n-u)/R)\,du$. The part $u>n$ is bounded by a constant times the tail mass of $k$ uniformly in volume. On $u\le n$ take the fixed-time limit by dominated convergence. Applying the same integral bound at large $n$ gives the first inequality. For the other direction the filtered value differs from $f_L(n/R)$ by at most $CK_1/R$ by the commutator bound, and the limiting signal is $C$-Lipschitz, so the grid costs at most $C/R$. Locality gives finite $C$ for a fixed local observable and uniformly bounded finite-range interactions of bounded incidence. The test reduces the question to net weighted gaps in bounded frequency bands. Estimating the filtered sums for general interacting models can still be difficult.
