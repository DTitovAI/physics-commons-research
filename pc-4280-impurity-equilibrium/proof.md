# A finite certificate for return to coupled equilibrium of an interacting fermionic impurity

## 1. Statement and scope

For [Physics Commons PC-4280](https://openrsi.foundation/openrsi-physics/commons/p/PC-004280/) we give sufficient conditions and certify an interior point. Use grand-canonical energies, with chemical potential zero, and units of reservoir half-width. There are two dot modes $d_\sigma$ and two independent reservoir channels $a_\sigma$ on $L^2(\mathbb R,de)$, one per spin. The reservoir one-body energy is multiplication by $e$. Set

$$
 J(e)=\frac1{\pi(1+e^2)},\qquad
 H_T=g\sum_\sigma [a_\sigma^\dagger(\sqrt J)d_\sigma+d_\sigma^\dagger a_\sigma(\sqrt J)],
 \qquad H_d=U(n_\uparrow-1/2)(n_\downarrow-1/2).
$$

**Theorem.** Take $g>0$, $0<\beta<\pi$ and the strict finite tests of Section 4. For every even dot state times the uncoupled thermal reservoir, the reduced state converges exponentially in trace norm to the dot restriction of the **coupled** equilibrium state. In particular the tests hold at

$$
 g=1,\qquad U=4,\qquad \beta=2\arctan(1/4).
$$

They persist on an open set in the three parameters and under sufficiently small additional number-conserving local Hamiltonian terms. In units of a general half-width $w$, multiply both energies $g,U$ by $w$, replace $J$ by $w/[\pi(w^2+e^2)]$ and divide $\beta$ by $w$. A common shift by $\mu N$ is immaterial to the trace-norm claim by gauge covariance and invariance of equilibrium.

The continuum is taken first. The bandwidth scale is finite, the tails extend over the whole real line and the reservoir is defined on the CAR algebra. The example has $\beta U$ about 1.96. There is a temperature restriction in the test. No coupling tends to zero, and neither the interaction nor the hopping is truncated in the estimates. This answers the request for sufficient conditions. It does not classify general spectral densities or give a low-temperature theorem.

## 2. Exterior coordinates for the observable

We give the reduction in some detail since signs and final-time insertions matter. Use four real dot Majoranas, ordered by spin with $x=d+d^\dagger$, $y=i(d^\dagger-d)$ within each pair. Use the rotated bath order $(y,-x)$ within each pair. Ordered products of distinct orthonormal Majoranas are the exterior basis, including the scalar vacuum. For arbitrary vectors use antisymmetrized products. Use the complexification of this real exterior space. In finite dimension its Euclidean norm is the normalized tracial Hilbert-Schmidt norm. Denote dot exterior annihilators by $b_j$, bath exterior annihilators by $a(f)$ in this section only. All exterior modes anticommute across factors. Write creation as a star and use real smearing vectors, extending contractions bilinearly.

Use column evolution $i[H,\cdot]$. A quadratic Hamiltonian acts by the exterior lift of its one-body Majorana rotation, by the product rule and antisymmetry. The bath rotation is $R_t(e)=\exp(teS)$, with $S_{21}=1$, $S_{12}=-1$, $S_{11}=S_{22}=0$ in each pair. The hopping acts as

$$
 V=g\sum_{j=1}^4 (a^*(f_j)b_j-b_j^*a(f_j)), \qquad f_j=\sqrt J\,{\bf e}_j.
$$

Indeed $x_d$ moves towards $y_{\rm bath}$ and $y_d$ towards $-x_{\rm bath}$. The dot derivation $L_d$ acts on the dot factor alone and is skew-adjoint. With $w_1,\ldots,w_4$ the dot Majoranas, $H_d=-Uw_1w_2w_3w_4/4$. On the monomial with index set $I$ the derivation vanishes for even size. For odd size it returns the complementary monomial with coefficient $-i(U/2)(-1)^{\sum_{j\in I}(4-j)}$.

The antisymmetric part of the reservoir two-point function in the rotated basis is $C(e)=-i\tanh(\beta e/2)S$. In a finite real bath basis put

$$
 D_C=\sum_{k<l} C_{kl}a_l a_k,\qquad W=\exp D_C .
$$

Taking the reservoir expectation equals taking the bath scalar coefficient after $W$, by the fermionic Wick rule. The transform commutes with the free evolution and with $L_d$. It replaces $a_k^*$ by $a_k^*+\sum_l C_{kl} a_l$ since the second commutator vanishes. Thus the added term in $WVW^{-1}$ is $-g\sum_{jl} b_j(f_j^T C)_l a_l$. Moving the new annihilator past a dot leg accounts for the minus sign.

These calculations can be used word by word in the hopping Dyson expansion in the continuum. For a finite collection of fields one uses the covariance restricted to their finite real span in the interaction picture. Equivalently the contraction on exterior products is defined algebraically in each finite degree. The rotated forms commute with the free evolution by invariance of $C$. No bounded operator $W$ on the entire infinite exterior space is assumed. The physical interaction is bounded since $\sqrt J$ has norm one. Each transformed vertex is also bounded uniformly in time by the CAR norm and $\|C\|\le1$. The ordered series at any fixed time converge absolutely in the corresponding norms. Only fixed-degree matrix elements of the transformation are used.

## 3. Exact damped representation

For a bath line created at one vertex and removed at a later vertex, with separation $t\ge0$, the two possible contractions are

$$
 f_j^T R_t f_l=\delta_{jl}e^{-t},\qquad
 f_j^T C R_t f_l=i\delta_{jl} k(t),
 \quad k(t)=\int_{\mathbb R}J(e)\tanh(\beta e/2)\sin(et)\,de .
$$

Odd integrands cancel the other entries. For $q=\tan(\beta/2)$, $\nu_n=(2n+1)\pi/\beta$ and $d_n=4/[\beta(\nu_n^2-1)]$,

$$
 k(t)=q e^{-t}-\sum_{n=0}^\infty d_n e^{-\nu_n t},\qquad
 d_n>0,\qquad \sum_n d_n=q .
$$

Integrate $J(z)\tanh(\beta z/2)e^{itz}$ over the upper rectangle of height $2l\pi/\beta$ with real range from minus to plus this height. The three added sides tend to zero even at $t=0$ by boundedness of the hyperbolic tangent there and quadratic decay. The pole at $i$ contributes $iq e^{-t}$, and the tangent poles have residue $2/\beta$ before multiplication by the other factors. At zero this gives the sum rule.

Introduce four exterior modes $r_j$ and countably many $m_{nj}$, starting in the scalar vacuum of these auxiliary modes. Define

$$
\begin{aligned}
 G={}& L_d-\sum_j r_j^*r_j-\sum_{nj}\nu_n m_{nj}^*m_{nj}\\
 &+g\sum_j(r_j^*b_j-b_j^*r_j-iq b_j r_j)
 +g\sum_{nj}\sqrt{d_n}(m_{nj}^*b_j+i b_j m_{nj}).
\end{aligned}
$$

The infinite weighted number operator has its diagonal self-adjoint domain. All remaining terms are bounded, since $\sum_n\sqrt{d_n}m_{nj}$ has norm $\sqrt q$. Hence this defines a strongly continuous semigroup. For every dot observable $O$ the physical bath average of $\tau_t(O)$ is exactly the auxiliary vacuum compression of $e^{Gt}$ applied to $O$.

To see this, move the auxiliary fields to the right of the dot factors in each ordered hopping word in both representations, with the same CAR signs. A creation at an earlier time can only contract with an annihilation at a later time. Free exterior propagation gives one factor of the corresponding one-particle propagator for each open leg on each subinterval. Expanding the final vacuum coefficient by the CAR gives all pairings with their exchange signs. An ordinary return uses $r$ alone. A thermal return carries the later dot factor $b_j$ and coefficient $-i g^2 q e^{-t}+i g^2\sum_n d_n e^{-\nu_n t}$ in the original vertex order. These are exactly the two kernels above, including the relative sign. The even dot propagator is identical between vertices. Equivalently, exterior annihilation removes one of the current open legs with its position sign, proving the pairing rule inductively. The sum rule permits the mode sums at each fixed order and bounded-vertex convergence then proves the identity. No cut on the number of occupied modes or thermal frequencies is made.

## 4. Finite test controlling the entire thermal tail

The joint scalar vacuum is killed by $G$. Pass to the quotient by this one direction, using orthogonal representatives. Split the quotient into $x$ with no $m$ legs (255 dimensions, the core) and $y$ with at least one $m$ leg. Thus

$$
 \dot x=Ax+By,\qquad \dot y=Dy+Fx .
$$

Here $A$ is the compression of the first line of $G$ and the $r$ terms to the nonempty dot and $r$ words with no $m$ legs. Put

$$
 a=2g\sqrt q,\qquad h=\pi/\beta-2g(q+\sqrt q).
$$

Then $\|B\|,\|F\|\le a$ and $\operatorname{Re}\langle y,Dy\rangle\le-h\|y\|^2$. In fact the four normalized $m$ combinations with coefficients $\sqrt{d_n/q}$ are orthogonal. Applied to the core the four outward creation terms land in orthogonal one-leg spaces, each with norm at most $g\sqrt q$. Apply the same argument to the adjoint for the inward bound. In the tail, the weighted number operator contributes at most $-\nu_0$. The dot derivation and ordinary $r$ hopping are skew. The Hermitian part of $-igq b_jr_j$ has norm $gq/2$ since it joins empty and double occupancy. For one normalized $m$ combination $v$, the Hermitian part of $v^* b_j+i b_j v$ is
$(v^*(b_j-i b_j^*)+(b_j^*+i b_j)v)/2$. Its norm is $1/2$ by the two $v$ occupation blocks and unitarity of $b_j-i b_j^*$. Compressing cannot increase these bounds. The four directions give the displayed constants.

**Test.** Find $\delta,\alpha>0$ and a positive symmetric matrix $P$ on the realification of the core such that, using $A$ also for its realification,

$$
 -A^T P-PA-I-\delta^2P^2>0,\qquad
 2\alpha h>a^2(\delta^{-2}+\alpha^2).
$$

For $x^T P x+\alpha\|y\|^2$ the two cross terms in its derivative are bounded above by $\delta^2\|Px\|^2+\delta^{-2}a^2\|y\|^2$ and $\|x\|^2+\alpha^2 a^2\|y\|^2$, respectively. Both remainders are strictly negative definite with uniform margins. The derivative estimate on the generator domain extends by density to exponential decay on the quotient. In the full space the row feeding the scalar from the quotient is bounded, so integrating it gives constants $K,c>0$ and a bounded functional $\ell$ such that, with $\Omega$ the vacuum,

$$
 \|e^{Gt}-|\Omega\rangle\ell\|\le K e^{-ct},\qquad \ell(\Omega)=1.
$$

**Integer certificate at the stated point.** Here $q=1/4$, $a=1$, $\beta<1/2$, and $h>4.78$. Choose $\delta=9/40$, $\alpha=5$. Then $2\alpha h>47.8>1600/81+25$. The remaining finite inequality is a computer-assisted part of the proof. The accompanying check.py generates and verifies a rational witness as follows.

* Enumerate subsets of the four dot and four pole coordinates with masks $x,y$. A creation or removal has the sign of the number of occupied earlier coordinates. Use the dot formula in Section 2 and the $r$ terms of Section 3. Drop only the empty word. Group by the smaller of the bitwise exclusive-or $x\oplus y$ and its four-bit complement. Hopping and pair removal preserve that exclusive-or, and the odd dot complement flips all its bits. There is one block of size 31 and seven of size 32.
* For each complex block $A_c$, obtain trial columns $\binom{X}{Y}$ spanning the numerical stable space of $\left(\begin{smallmatrix} A_c&0.24^2 I\\ -I&-A_c^*\end{smallmatrix}\right)$. Hermitianize $YX^{-1}$, realify and round after scaling by $s=10^6$ to obtain an integer matrix $R$. This is only a way to propose integers.
* The entries of $A_4=4A$ are small exact integers from the bit operations above. Check symmetry and positivity of both
$$
 R,\qquad -400s(R A_4+A_4^T R)-1600s^2 I-81 R^2 .
$$
These checks use arbitrary-precision integers. Starting with previous pivot one, replace the remaining upper triangle by $(d H_{jk}-H_{ij}H_{ik})/d_{\rm prev}$ at pivot $d=H_{ii}$, requiring zero remainder. By the determinant identity for bordering a leading minor these pivots are the successive leading principal minors. All are positive for both matrices in every block. Thus $P=R/s$ blockwise passes the test. The realified direct sum is taken in the associated permuted order.

No spectral accuracy assumption on floating point eigensolvers enters this implication. The strict inequalities, with this same fixed metric in the full finite core, persist by continuity even under perturbations of the dot Hamiltonian that mix blocks.

## 5. Why the limit is the coupled equilibrium state

Denote by $\omega_0$ the product of the tracial dot state and the free thermal reservoir. In the reference dynamics the dot has zero energy. The physical Hamiltonian differs by the bounded, even, gauge-invariant $H_d+H_T$. The standard bounded KMS perturbation theorem of Araki gives a unique coupled KMS state $\omega_\beta$, normal in the representation of $\omega_0$. For precisely this CAR formulation see [Cornean, Moldoveanu and Pillet, p. 7, before Remark 1](https://arxiv.org/abs/1305.4410). Multiplication by energy on the full real line is self-adjoint. The equilibrium statement uses no finite-volume Gibbs trace on this line.

Write $c_O=\ell(O\otimes\Omega_{\rm aux})$. By Sections 3–4, averaging $\tau_t(O)$ in the free bath gives $c_O I$ plus an exponentially small dot operator. To identify $c_O$ we prove, for finite field polynomials $B,C'$,

$$
 \omega_0(B^*\tau_t(O) C')\longrightarrow c_O\,\omega_0(B^* C').
$$

Here bath fields may have arbitrary square-integrable smearing. This step is needed because the coupled state can be correlated with the reservoir.

First move external fields into dot and bath groups, splitting into homogeneous parities, and expand the evolved bath factor in thermal Wick products. Concretely its coefficient vector is transformed by $W$ and the physical product corresponding to each remaining bath wedge is obtained by $W^{-1}$. Wick's formula then cancels all internal bath pairings of this remaining wedge. Each of its $p$ legs must pair with a different external bath field. The number $p$ is bounded by the total external degree. For $p=0$ the resulting expression is the one with the free bath average in place of the evolved operator and has the claimed limit.

For clarity, the terms with $p>0$ can be estimated without norm bounds for high-degree Wick polynomials. A choice of $p$ external partners gives an alternating contraction of the remaining wedge with $p$ linear forms, up to external pairings and parity signs. Each form has an $L^2$ representative, since the two orders of a thermal two-point function use bounded operators $I\pm C$. Equivalently this contraction is the final bath scalar projection after applying $p$ exterior annihilators. Signs from passing external dot factors depend only on degrees and give bounded final dot functionals.

Move a final annihilator backwards through an ordered transformed hopping word. Through free bath propagation it pulls back by $R_t$, and it commutes with the even dot evolution. Its commutator with the creation vertex $a^*(f_j)b_j$ is the overlap with $f_j$ times $b_j$. Its commutator with either return vertex vanishes. A term reaching the initial bath vacuum without a commutator vanishes. Repeat for the other annihilators, anticommuting past the inserted $b_j$'s. This selects $p$ distinct outgoing vertices, with a finite sum over orders and directions. Between these marked times all unmarked vertices are still paired, **including lines across marked times**. The pairing argument of Section 3 works with the inserted odd dot factors since moving a bath field past one gives the same minus sign in either space.

Consequently for $0<s_1<\cdots<s_p<t$ each integrand, up to a fixed bounded final functional and constants, has the form

$$
 \left(\prod_{l=1}^p u_l(R_{t-s_l}f_{j_l})\right)
 e^{G(t-s_p)} b_{j_p}e^{G(s_p-s_{p-1})}\cdots b_{j_1}e^{G s_1}
 (O\otimes\Omega_{\rm aux}),
$$

where each $u_l$ is a bounded linear form. All rearrangements follow first at finite order and then by the fixed-time exponential majorant, also with $p$ marked vertices. Each overlap is bounded and tends to zero for fixed $s_l$ by the Riemann-Lebesgue lemma applied to products of two $L^2$ functions. Since $b_j\Omega=0$, Section 4 gives $\|b_j e^{Gu}\|\le K e^{-cu}$. The last free interval has bounded norm. The integrand extended by zero outside the simplex is bounded by a constant times $e^{-c s_p}$, integrable on the ordered infinite simplex for every fixed $p$. Dominated convergence proves the claim.

In the reference GNS space the polynomial vectors are dense and $\|\tau_t(O)\|=\|O\|$. This proves weak operator convergence to $c_O I$ and hence convergence against normal states on this bounded set. Invariance of the normal coupled KMS state now implies $c_O=\omega_\beta(O)$. Finally apply the exponential free-bath-average estimate to a dot matrix basis. Finite dimension converts it to uniform trace-norm convergence for the initial states in the theorem. No exponential rate for arbitrary external bath perturbations was needed.

## 6. Memory obstructions and comparison

A nonconstant even dot observable commuting with the dot Hamiltonian and all coupling fields retains its expectation and prevents the conclusion. An uncoupled spin occupation in a density-density model is an example. A separate obstruction already occurs for a quadratic dot with a bound one-particle mode. Change the initial occupation of a dot orbital $u$ from zero to one with other occupations fixed. The occupation difference at time $t$ is $|\langle u,e^{-ith}u\rangle|^2$ for one-body operator $h$. Its Cesàro limit is the sum of squares of atomic masses of the spectral measure of $u$, by integrating the two-energy formula and using dominated convergence. Nonzero overlap with an eigenmode precludes common relaxation. In the full-line example the one-body bath component of an eigenvector with nonzero dot component would contain $\sqrt{J(e)}/(e-E)$, which is not square integrable. The many-body conclusion uses the full decay estimate, since the one-body check alone would not exclude interacting memory.

[Submission 3093](https://github.com/OpenRSI-Foundation/physics-commons/issues/3093) discusses both obstructions, a small residual-width regime and a high-temperature wide-band regime. The new step here is a finite strict dissipation certificate with an all-orders tail estimate at width and hopping both one, together with the insertion argument identifying the limit. See review.md for related work and limitations.
