# Exact oscillations with uniform local leakage from a scar tower in a static weak-ETH setting

Denis Titov · Independent researcher · [PC-13957](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13957)

## 1. Restricted statement

**Partial result for PC-13957.** There is a connected periodic interacting qubit chain and **one fixed** bounded-range perturbation direction $V$ for which the following statements hold for every real $g\ne0$, including arbitrarily small fixed $g$.

* The original permutation-symmetric tower has no nonzero invariant subspace left under $H(g)$. The prepared product state has squared leakage norm $8g^2L/9$ outside the tower.
* At the measurement cell the local perturbation couples every old Dicke level to an explicit unit vector outside the tower with matrix element of magnitude at least $|g|\sqrt{5/22}$. Section 4 also gives lower bounds on summed outside spectral weight, including a bound for the translation-invariant sum in the sector of cell momentum zero.
* An old tower level at energy 4 has a nonzero matrix element of $V$ to an orthogonal eigenstate of $H(0)$ at energy zero. The latter has the infinite-temperature marginal on every fixed interval up to exponentially small errors. This holds for a simultaneous energy and cell-momentum eigenvector. For each fixed interval, a fraction tending to one of the central-shell eigenvectors in that basis has a locally thermal marginal.
* A bounded local observable in the same preparation has expectation $-\cos(2\sqrt{1+g^2}\,t)$, with equilibrium value zero. This identity already holds at finite size.

The background assertion here is static weak ETH in a central energy window of $H_0$, including cell momentum zero. The uniform local coupling is to the complement of the original tower. The separate coupling to a specified locally thermal eigenstate is exponentially small. The model permits a new protected tower. We leave open the stronger existence question with an independently established thermalizing background in all relevant conserved-density sectors or with size-uniform coupling specifically to thermal eigenstates. The construction uses translation by one cell of three qubits throughout.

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

The tower even lies strictly between the spectral extremes at extensive distances. Use in each cell a weight-one $h$ eigenvector with eigenvalue $\pm\sqrt3$. The field expectation is zero and the cross-cell contribution has magnitude at most $m\sqrt3$, giving trial energies beyond $\pm3m$ on the respective sides. Below we prove a static diagonal typicality estimate about energy density zero, including the part of the ladder carrying asymptotically all the prepared weight in any fixed energy-density neighborhood of zero.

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

### 4.1 Uniform local coupling out of the tower

Use one three-qubit cell as the translation unit. Write $V=\sum_j v_j$ in the order in §2, and put $Q=I-P$. For the cell containing $c_1$ in the observable, set
$$
 R_j=\tfrac12(I-\mathrm{Swap}_{a_j,c_j}),\qquad
 w_j=(X_{c_j}-X_{a_j})/2.
$$
The range of $R_j$ has a singlet on that pair and lies in $S^\perp$. For a normalized old $Y$-Dicke level $D_E$, $R_j V D_E=R_j v_j D_E$ because all other cells commute with $R_j$ and $R_jD_E=0$. Suppressing the cell labels,
$$
 R_j v_j D_E =
 \left[w_j+\tfrac12 (X_a-X_c)Z_b+\tfrac12 (Z_a-Z_c)X_b\right]D_E.
$$
The one-flip summand is orthogonal to the two-flip terms. Indeed $D_E$ is an eigenvector of the product of all $Y_i$, and $X_i$ and $Z_i$ each change its parity. The two-site correlation is
$$
 \langle X_a X_c\rangle_{D_E}=\frac{L^2-E^2}{2L(L-1)} .
$$
To see this, the sum of the squares of the three collective Pauli operators is $L(L+2)$ on spin $L/2$. The $Y$ square contributes $E^2$ and the $X$ and $Z$ expectations of squares are equal by rotation around $Y$. Remove the $L$ equal-site terms of the $X$ square and use permutation symmetry.

Consequently, setting $c_E=\|w_j D_E\|$,
$$
 c_E^2=\frac{L(L-2)+E^2}{4L(L-1)}
       \ \ge\ \frac{L-2}{4(L-1)}\ \ge\ \frac5{22}.
$$
The last inequality uses $L\ge12$. The explicit unit vector $\xi_{j,E}=w_jD_E/c_E$ is outside the tower and satisfies
$$
 \langle\xi_{j,E}|V|D_E\rangle
 =\langle\xi_{j,E}|v_j|D_E\rangle=c_E.
$$
Thus the matrix element of $g v_1$ has magnitude at least $|g|\sqrt{5/22}$ right at the measurement cell. For the prepared product state $\psi$ a direct subtraction gives $R_1 v_1\psi$ equal to the difference of the two one-hole words at $c_1$ and $a_1$, of squared norm 2. The bound for individual levels does not extend to every superposition, as the kernel in §4 illustrates.

### 4.2 Interpretation in the energy basis of the unperturbed chain

The vector $\xi_{j,E}$ need not be an energy eigenvector. There is also a bound on the **sum** of squared matrix elements to outside energy eigenvectors. Write $\Pi_\Delta(E)$ for the spectral projector of $H_0$ on $[E-\Delta,E+\Delta]$. It commutes with $Q$. Only three field sites, one within-cell triangle and two cross-cell triangles can enter $[H_0,v_1]$. As $\|h\|=\sqrt3$ and $\|v_1\|\le3$, its norm is at most $6(3+6\sqrt3)<81$. Applying the spectral second-moment bound to $Qv_1D_E$ gives
$$
 \|Q\Pi_{256}(E)v_1D_E\|^2
 \ge \frac5{22}-\frac{81^2}{256^2}>\frac18 .
$$
Here the local operator can change momentum.

For the actual translation-invariant sum one can retain **cell momentum zero**. Distinct $R_i,R_j$ commute and $R_iR_jVD_E=0$ for $i\ne j$. Thus the vectors $R_jVD_E$ are orthogonal projections of $QVD_E$ onto mutually orthogonal directions whenever nonzero. It follows that $\|QVD_E\|^2\ge 5m/22$.

To localize this last estimate in energy, put $B_j=[H_0,v_j]$. Its support is in three consecutive cells, hence in at most nine sites. We claim
$$
 \|Q\textstyle\sum_j B_jD_E\|^2\le59m\,81^2.
$$
There are at most $5m$ ordered pairs of overlapping three-cell neighborhoods, with inner products bounded in modulus by $81^2$ after projection. For disjoint neighborhoods the inner product is
$$
 \langle B_i^\dagger B_j\rangle_{D_E}-
 \mathbb E_\pi\langle B_i^\dagger U_\pi B_j U_\pi^\dagger\rangle_{D_E},
$$
since the permutation average of $U_\pi$ is $P$. Whenever the permuted support misses that of $B_i$, the two expectations agree by a permutation fixing the latter support pointwise. The probability of an intersection is at most $9^2/L$ by a union bound. Thus the remaining sum is bounded in modulus by $m^2(2\cdot9^2/L)81^2=54m\,81^2$. This proves the claim.

Write $\Pi_{\rm cell,0}$ for the zero-momentum projector. The vector $QVD_E$ is already in this sector. Its centered energy moment is the norm squared just bounded, because $(H_0-E)QVD_E=Q\sum_j B_jD_E$. Therefore
$$
 \|Q\Pi_{\rm cell,0}\Pi_{2048}(E)V D_E\|^2
 \ge m\left(\frac5{22}-\frac{59\cdot81^2}{2048^2}\right)>\frac m8 .
$$
The widths are loose constants independent of size. All squared transition weights acquire a factor $g^2$ for the perturbation $gV$ or $g v_1$.

These projections resolve the coupling question only in the indicated senses. They do not select eigenstates with thermal local marginals. For a single local term **with** the momentum-zero projection the amplitude is $1/m$ times that for $V$, by translation. In particular, no uniform bound to an individual thermal energy eigenvector follows from either sum.

## 5. A separate, exponentially weak transition to a locally thermal eigenstate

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

The initial state has nonzero weight on this level. This is a transition between different energies, within the same cell momentum. Degeneracy at energy zero does not require rotating a scar into the witness. The witness has explicitly removed that component. Both states have cell momentum zero, so $\langle\chi|v_1|D_4\rangle=\langle\chi|V|D_4\rangle/m$. The central binomial estimate makes even the total matrix element exponentially small. This one state cannot account for the uniform lower bounds in §4. Its existence does not control the thermal character of the other coupled states.

### Static test in the central shell

Take the window $|E|\le L^{2/3}$ and a simultaneous eigenbasis of $H_0$ and cell translation, including the above vectors. The normalized trace of $H_0^2$ is $O(L)$ by tracelessness and bounded overlap. Thus this window contains a fraction $1-O(L^{-1/3})$ of the Hilbert dimension. A fixed local traceless test $A$ has the same diagonal as its cell translation average $\bar A$ in this basis. The normalized trace of $\bar A^\dagger\bar A$ is $O(1/L)$, again by disjoint-support factorization. The mean squared diagonal error in the window is $O(1/L)$. Applying a finite local operator basis gives convergence in trace norm in density for every fixed interval.

The same argument works **within cell momentum zero**. Inserting the momentum projector costs a factor $1/m$ on the identity translation. For every nonidentity shift by $j$ cells the permutation has $3\gcd(m,j)\le L/2$ cycles. Against any bounded product on a fixed number of sites its trace is $O(2^{L/2})$, by expanding in Pauli strings and taking the two-dimensional trace around each cycle. Polynomially many such terms remain negligible. The projected dimension is asymptotic to $2^L/m$ and the two normalized second-moment estimates survive. This certifies weak diagonal ETH near the prepared density in the relevant translation sector. It does not imply dynamical chaos, or ETH in every possible finer sector.

A limitation is visible already for $H_0=F$ alone. This independent-spin chain satisfies the same trace estimates, while a polarized product state precesses indefinitely. A density-one statement in the counting measure on eigenvectors places no corresponding lower bound on a measure weighted by transition strengths. We have neither resolved the background by every additional conserved density nor demonstrated relaxation within those sectors. The commutator observable still has zero expectation in any matching stationary ensemble whenever that ensemble exists.

## 6. Structural test and limits

A useful sufficient mechanism is an invariant orbit with a nonzero *net local weight* at a surviving energy difference, even if no old eigenvector remains. For clarity, at finite volume group the matrix elements as

$$
 \mu_L=\sum_{E,E'}\langle\psi|\Pi_E O\Pi_{E'}|\psi\rangle\,\delta_{E-E'}
           -\langle O\rangle_{\rm eq}\delta_0
$$

using the perturbed spectral projectors. If these complex measures have uniformly bounded variation and converge against bounded continuous tests to $\mu$, the fixed-time limit is its Fourier transform. In this class decay is equivalent to the positive-time Rajchman property of the centered measure. A nonzero atom rules decay out by averaging the transform against its opposite phase on $[0,T]$ and applying dominated convergence. An integrable density implies decay. In the atom-plus-integrable-density class absence of atoms is therefore necessary and sufficient. For a singular continuous part absence alone need not ensure decay. No uniform total variation bound for general many-body preparations is assumed here.

For the constructed observable the two weights are exactly $-1/2$ at $\pm2r$ for every allowed length. The moving tower is responsible for these weights. The chain exemplifies survival after old-tower mixing even with an extensive initial escape matrix element. The example only establishes persistence with the projected coupling and static background specified in §1.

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
