# A certified total entanglement gap for the eight-site antiperiodic Holstein ring

Denis Titov · PC-91501

For the exact parameters and electronic versus phonon partition in [Mr Jordan's proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/14670) I obtain
$$
 \boxed{0.696790\le E_{\rm sep}-E_0\le 0.696965}
$$
in total units of $t=1$. The width is $0.000175$. The method for controlling the physical energy uses a positive ground-state functional on a compact cube. Only polynomials used to test this functional are truncated. Their lost terms enter the bound explicitly.

## 1. Conventions and comparison

Take exactly four spinless electrons on eight sites, seam $c_9=-c_1$, hopping and oscillator frequency one, unshifted coupling $3/2$ and no zero-point energy. The prior [separable calculation](https://github.com/jjoshua2/open-problems/blob/8ebcb0602e03800b897e6392e9332a9a67b32c76/research/certified-Holstein-P6-AP8-exact-separable-scalar-minimum/RESULT.md) is used in Section 6 with a fresh, coarser interval check. The proposal combines it with a [physical lower bound](https://github.com/jjoshua2/open-problems/tree/f4b00711a5afd567aed3d9b4b681e532dc3f8906/research/certified-Holstein-AP8-relative-M6-rank78-lower) and [variational upper bound](https://github.com/jjoshua2/open-problems/blob/57ab9eebc51c8898a4545dfe847f16eded7d5124/research/certified-Holstein-AP8-centered-rank-variational-upper/independent/README.md) to report $[-11.55,-11.388161391493]$ for $E_0$. The following two-sided physical certificate is independent of those bounds.

Use increasing occupation order. Internal hops have matrix element $-1$. Crossing the antiperiodic seam has an additional minus from crossing three occupied orbitals, so also gives $-1$. Write $A$ for positive adjacency on the 70 four-element subsets $s$, with one edge per neighboring unlike pair swapped. Put $S_{si}=2n_i(s)-1$, $c=3/4$ and make the unitary oscillator change $b_i=-c+a_i$ followed by parity, equivalently $b_i=-c-a_i$. Then
$$
 H=-9/2-L,\qquad L=A-N+c\sum_i S_i(a_i+a_i^\dagger),\qquad
 N=\sum_i a_i^\dagger a_i .
$$
Indeed the constant is $8c^2-3c\cdot4=-9/2$. All diagonal blocks are displaced number operators with sign reversed plus a constant and the off-diagonal part is bounded. Thus $L$ is self-adjoint, bounded above and has compact resolvent. Write $\lambda=\max\sigma(L)$.

## 2. A positive functional for the top eigenvalue

Use real unnormalized coherent vectors
$$
 e(u)=\sum_{n\in\mathbb N^8} \frac{c^{|n|}u^n}{\sqrt{n!}}|n\rangle,\qquad
 n!=\prod_i n_i!,\quad u\in K=[-1,1]^8.
$$
Consider vectors with blocks $\int_K e(u)\,dm_s(u)$ for nonnegative finite measures. This cone is closed in Hilbert norm. Convergence bounds all masses by the vacuum coefficients, weak compactness on $K$ gives a subsequence, and each Fock coefficient passes to its limit.

The diagonal semigroup on block $s$ sends $e(u)$ to
$$
 \exp\left(c^2\int_0^t S_s\cdot u(v)\,dv\right)e(u(t)),
 \qquad u(v)=S_s+(u-S_s)e^{-v}.
$$
Differentiate the series to verify the formula, with $u(v)\in K$. Adjacency also preserves the cone, so the full $e^{tL}$ does by the convergent bounded-perturbation Dyson series. Take as seed the sum of the 70 block vacua. It has nonzero projection on the top eigenspace. In oscillator position space one can take a maximizing state componentwise nonnegative, since absolute values decrease the Dirichlet form, leave the diagonal potential unchanged and increase or preserve the adjacency form. The vacuum Gaussian in these coordinates is strictly positive. Thus the large-$t$ limit of $e^{t(L-\lambda)}$ on the seed is a nonzero top eigenvector in the cone. Normalize its representing measures by $\sum_s m_s(K)=1$. Neither simplicity of the eigenvalue nor a claim of localization of phonon occupations is required.

For a finite real test ket with coefficients $c^{|n|}q_{s,n}/\sqrt{n!}$ define its coherent overlaps
$$
 F_s(u)=\sum_n \frac{(c^2)^{|n|}}{n!}q_{s,n}u^n .
$$
Moving $L$ onto that ket, or differentiating the coherent flow, gives the polynomial operator
$$
 (\mathcal L F)_s=\sum_{t\sim s}F_t+(S_s-u)\cdot\nabla F_s+c^2(S_s\cdot u)F_s .
$$
Consequently $m(F)=\sum_s\int F_s\,dm_s$ satisfies
$$
 m(\mathcal L F)=\lambda m(F),\qquad m(1)=1,\qquad |m(F)|\le\|F\|_\infty . \tag{1}
$$

## 3. Iteration and its defects

Use $D=15$, $U=2^{27}$, $Q=2500$, $R=17221$, $\rho=R/Q=6.8884$, $K_*=510$. Let $x=Uq$ be integer coefficients through degree $D$, initially $x_{s,0}=U$ with all others zero. For a row $(s,n)$ of degree $d$, form
$$
 z_{s,n}=16\left((D-d)x_{s,n}+\sum_{t\sim s}x_{t,n}
 +\sum_i S_{si} n_i x_{s,n-e_i}\right)
 +9\sum_i S_{si} x_{s,n+e_i} . \tag{2}
$$
Out-of-range entries contribute zero. In the chosen factorial basis $z$ represents $16(\mathcal L+D)x$ through degree $D$. Replace $x$ by the nearest integer to $Qz/[16(QD+R)]$ componentwise, breaking ties away from zero. Denote by $F_j$ the polynomial after $j$ steps including $F_0=1$.

Write $w_d=(9/16)^d/d!$, $M_n=d!/n!$. At step $j$ compute
$$
 T_j=\max_s\sum_{|n|=D} M_n |x_{s,n}| .
$$
The only discarded term in one operator application is multiplication of the top homogeneous part by $c^2 S_s\cdot u$. Its sup norm on the cube is at most $(9/2)w_D T_j/U$. Rounding alone in a step costs at most
$$
 \frac1{2U}\sum_{d=0}^D 8^d w_d<\frac{91}{2U}
$$
by the multinomial identity. Hence, putting $c_j=m(F_j)$,
$$
 \left|c_{j+1}-\frac{D+\lambda}{D+\rho}c_j\right|
 \le \frac{91}{2U}+\frac{(9/2)w_D T_j}{U(D+\rho)} . \tag{3}
$$
If $\lambda\ge\rho$ the multiplier is at least one. As the full sum of defects is less than one, induction from $c_0=1$ gives
$$
 c_{K_*}\ge C=1-\frac{91 K_*}{2U}
 -\frac{(9/2)w_D\sum_{j<K_*}T_j}{U(D+\rho)}>0.99681 .
$$
This is an overlap bound conditional on the only case needing an upper bound. The trial need not be positive pointwise.

## 4. Both energy bounds

Use $x,z$ at the final step. Let
$$
 B_d=\max_s\sum_{|n|=d}M_n|Qz_{s,n}-16(QD+R)x_{s,n}|.
$$
The sup norm of $(\mathcal L-\rho)F_{K_*}$ is bounded by
$$
 E=\frac1U\left(\frac1{16Q}\sum_d w_d B_d+\frac92 w_D T_{K_*}\right)<0.00016953 .
$$
By (1) and (3), $\lambda\le\rho+E/C<6.888571$, also automatic if $\lambda<\rho$. Conversely let $P_d=\sum_{s,|n|=d}M_n x_{s,n} z_{s,n}$ and $M_d^*=\sum_{s,|n|=d}M_n x_{s,n}^2$. The Rayleigh quotient on the finite ket gives
$$
 \lambda\ge\frac{\sum_d w_d P_d}{16\sum_d w_d M_d^*}-D>6.888397 .
$$
The omitted degree $D+1$ is orthogonal to this ket. Consequently $E_0\in[-11.388571,-11.388397]$.

## 5. Reproducible finite part

Run [check.py](check.py), which builds and runs [iterate.cpp](iterate.cpp). The latter implements (2) with seven electronic representatives. Rotations and reflections permute occupations and powers together. Complement of the mask also negates all oscillator coordinates, hence multiplies a degree-$d$ coefficient by $(-1)^d$. These operations preserve (2), initialization and the odd rounding rule. Thus ties between minimizing transformations give the same coefficient by induction. The program enumerates all 70 masks, uses their multiplicities for Rayleigh sums and checks that the full directed edge count is 320. The number of monomials per representative is $\binom{23}{8}=490314$. The degree weights are checked to sum to $8^d$ separately.

As a separate diagnostic [reference.py](reference.py) builds a small instance of the same iteration with $D=3$, enumerates all 70 electronic states, computes each fermionic sign and scatters each input column into the full coefficient table. The integer sums for degrees 0 through 3, including each maximum, agree at every step 0 through 11. The final degree-15 bounds use the full run of check.py.

In [check.txt](check.txt) each degree row after the step header is $d,P_d,M_d^*,B_d$. The two header sums are
$$
 \sum_{j<K_*}T_j=14377286124998466171456,\quad T_{K_*}=33598595845753326488 .
$$
All coefficients are checked to have magnitude at most $4U$ at each step including the final one. Inductively the preceding step uses only bounded coefficients. Each $|z|$ is at most $16(D+8+9/2)4U=440\cdot4U$, so the signed 64-bit updates, including scaling by $Q$, fit. The factorials through $15!$ fit. Absolute quadratic sums per degree are bounded by $70\cdot8^{15}(4U)^2\cdot440<2^{127}$, as required for signed 128-bit accumulation. The linear residual and top sums are smaller than this bound. Final combinations and comparisons are exact rational arithmetic. No floating-point eigenvalue or nonrigorous phonon cutoff enters the bounds.

## 6. Separable energy and closure

For completeness, here is the scalar argument of the proposal in our normalization. For any electronic density matrix with occupations $d_i$, completion of oscillator squares in a product state gives the exact phonon and coupling minimum $-(9/4)\sum_i d_i^2$, attained by coherent amplitudes $-(3/2)d_i$ in the original convention. Write $d_i=1/2+\delta_i$, $\sum_i\delta_i=0$. Linearizing the negative square by minimization over real zero-sum vectors $v$ gives
$$
 -\frac94\sum_i d_i^2=-\frac92+
 \min_v\left(\frac19\sum_i v_i^2+\sum_i v_i d_i\right).
$$
The minimizer is $v_i=-(9/2)\delta_i$. Let $T$ be the one-particle hopping including the seam, $V=\operatorname{diag}v$, $y=\sum_i v_i^2/8$. Minimization over electronic states at fixed $v$ gives the sum of the lowest four eigenvalues of $T+V$. Since it has trace zero this sum is at least $-\tfrac12\operatorname{Tr}|T+V|$. Average $(T+V)^2$ over the eight powers of the signed antiperiodic shift. The cross terms average to zero and the average is $T^2+yI$. Trace concavity of the square root bounds $\operatorname{Tr}|T+V|$ above by $\operatorname{Tr}\sqrt{T^2+yI}$.

Equality in both bounds holds at $v_i=(-1)^i\sqrt y$. In momentum space the stagger couples pairs $q,q+\pi$ with opposite hopping eigenvalues. Each pair contributes eigenvalues $\pm\sqrt{4\cos^2 q+y}$ for $q=(2j+1)\pi/8$. Thus the exact product infimum is the minimum on $y\ge0$ of
$$
 -9/2+8y/9-2\left(\sqrt{2+\sqrt2+y}+\sqrt{2-\sqrt2+y}\right).
$$
The derivative is strictly increasing and changes sign on $[0,8]$. The check brackets the root by 48 rational bisections with integer square-root intervals and evaluates the function on that bracket, obtaining $[-10.691607,-10.691606]$.

The lower bound passes to trace-norm closed separable states of finite energy as follows. Finite energy controls expected total oscillator number by the infinitesimal form bound on field terms. On the phonon subsystem project onto total number at most $m$ and replace the discarded diagonal block by vacuum with its electronic marginal, discarding off-block coherences. This is a local trace-preserving channel with finite-dimensional output, so the resulting state is separable by continuity and compactness of the finite-dimensional separable set. The kinetic term is unchanged and the number expectation converges by monotone convergence. The field expectations converge as well. For annihilation the difference from the compression is $b_i(1-P_m)$, whose expectation with the bounded occupation factor tends to zero by Cauchy–Schwarz and the expected number tail. Use adjoints for creation. The vacuum replacement adds no field contribution. This proves the lower bound for the stated closure, with the product upper bound unchanged.

Combining both enclosures yields the claimed total gap. It makes no assertion about the excitation spectrum or a thermodynamic phase.
