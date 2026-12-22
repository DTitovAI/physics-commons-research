# A conditional logarithm bound for qubit routing through a hub

[Physics Commons PC-90612](https://openrsi.foundation/openrsi-physics/commons/p/PC-090612/) · partial result

## 1. Statement

Write $m=\lfloor n/2\rfloor$. For the exact star model in the problem, including arbitrary integrable one-site terms and integrable edge terms of operator norm at most one,

$$
 T_n\ \ge\ \frac{\log 2}{\operatorname{arcosh}2}\sqrt m. \tag{1}
$$

There is no switching scale in this estimate. It suffices to ask for the permutation exchanging two disjoint sets of $m$ leaves in pairs, with the hub and any spare leaf fixed. Even a fixed positive squared normalized trace overlap with this permutation takes time $\Omega(\sqrt n)$ as $n$ grows. The proof is for tensor-product qubits. Sections 7 and 8 give endpoint estimates for general bottlenecks and show that near-maximal entanglement alone requires and admits time of order $\sqrt n$ on the star. The question $T_n=o(n)$ remains unresolved by (1).

All logarithms are natural. Throughout, zero eigenvalues of states are omitted in spectral logarithms, with the logarithm set to zero on the kernel. Inverses on a support use the same convention.

## 2. A local second moment

Let $\rho=\rho_{bC}$ be any density operator, let $D_b=\dim b$, and set $\sigma=I_b\otimes \rho_C$. Then

$$
 \operatorname{Tr}\rho(\log\rho-\log\sigma)^2
 \le \operatorname{arcosh}^2 D_b. \tag{2}
$$

Indeed $\rho\le D_b\sigma$. To see this, average the conjugates of $\rho$ by the $D_b$ powers of a diagonal clock unitary on $b$ with distinct $D_b$-th roots of unity. This kills off-diagonal blocks. The average dominates $\rho/D_b$ and each diagonal block is at most the sum of all the diagonal blocks, $\rho_C$. In particular $\operatorname{supp}\rho\subseteq\operatorname{supp}\sigma$.

Use eigenpairs $(p_i,u_i)$ of $\rho$ and $(q_j,v_j)$ of $\sigma$ on the respective supports. Give the real number $Y_{ij}=\log p_i-\log q_j$ probability $p_i|\langle u_i,v_j\rangle|^2$. The probabilities sum to one. Expansion in these two bases gives

$$
 \mathbb E Y^2 = \operatorname{Tr}\rho(\log\rho-\log\sigma)^2,
 \qquad
 \mathbb E e^{-Y}\le\operatorname{Tr}\sigma=D_b,\qquad
 \mathbb E e^{Y}=\operatorname{Tr}(\rho\sigma^+\rho)\le D_b.
$$

For the first identity the two mixed terms agree under the trace since $\rho$ commutes with its logarithm. For the last inequality, the matrix $M=\sigma^{+1/2}\rho^{1/2}$ (inverse square root on the support) has $MM^\dagger\le D_b I$, hence $M^\dagger M\le D_b I$. Multiply this last inequality on both sides by $\rho^{1/2}$. The series for $s\mapsto\cosh\sqrt{s}$ has nonnegative coefficients, so the function is convex on $s\ge0$. Consequently

$$
 \cosh\sqrt{\mathbb E Y^2}\le\mathbb E\cosh Y\le D_b,
$$

which proves (2). In particular the bound is independent of the size of $C$.

## 3. Entropy along an absolutely continuous unitary path

For a normalized pure state $\psi$ on a bipartition $A:bC$ let $S$ be the entropy on $bC$. Suppose its generator is a sum of terms local to either side and a term $K$ on $A b$ alone. For almost every time,

$$
 |\dot S|\ \le\ 2\operatorname{arcosh}(D_b)\,\|K\psi\|. \tag{3}
$$

Here and below operators are extended by identities. For clarity about changes of rank, write the coefficients of $\psi$ as a rectangular matrix $X$ with row index $bC$, so $\rho=XX^\dagger$. Then

$$
 S=\tfrac12\operatorname{Tr} f\left(\begin{bmatrix}0&X\\ X^\dagger&0\end{bmatrix}\right),
 \qquad f(s)=-s^2\log s^2,\quad f(0)=f'(0)=0 .
$$

The function is $C^1$. For a Hermitian matrix $B$ the differential of $\operatorname{Tr}f(B)$ in direction $E$ is $\operatorname{Tr} f'(B)E$. This follows first for polynomials by cyclicity, then by uniformly approximating $f'$ on a compact spectral interval by polynomials, integrating and using the trace identity along line segments. In finite dimension the differential is continuous. Evaluating it by a singular value decomposition of $X$, and using the constant norm, gives $\dot S=-2\operatorname{Re}\langle\dot\psi,(\log\rho)\psi\rangle$. The trace expression is absolutely continuous on the propagator path because an integrable Hamiltonian gives an absolutely continuous state and the differential is bounded on its compact range.

Local generators have zero differential by invariance under local unitaries. Thus we may substitute $-iK\psi$ for $\dot\psi$ in this differential. The expectation of $K\log\sigma$ is real since $K$ commutes with $\log\sigma=I_b\otimes\log\rho_C$. Subtract $\log\sigma$ in the differential. Cauchy-Schwarz and (2) give (3). This argument neither differentiates $\log\sigma$ nor assumes an eigenvalue gap.

## 4. Trace orthogonality on the star

Represent $U(t)$ by its normalized Choi vector, applying it to the physical halves of a product of site-by-site Bell pairs. The other halves are formal reference indices of the matrix. They never enter a control. The physical marginal is exactly the normalized identity at every time. Let $A$ consist of the first set of $m$ leaves and their reference indices. Let $b$ consist only of the physical hub and let $C$ contain the rest, including the reference of the hub.

For an operator on an edge $bj$, write $P_s$ for normalized partial trace over site $s$ with an identity put back there. Define

$$
 g_j=(1-P_b)(1-P_j)h_{bj},\qquad K=\sum_{j\in A\ \mathrm{physical}} g_j .
$$

The two projections commute and are orthogonal projections in normalized Hilbert-Schmidt inner product. Each $h_{bj}-g_j$ is a sum of one-site terms and a scalar. All other edges lie on the hub side, so (3) applies. Write $\tau$ for normalized physical trace. Tracing over $j$ gives $\tau(g_jg_k)=0$ for $k\ne j$. Thus pointwise almost everywhere

$$
 \|K\psi\|^2=\tau(K^2)=\sum_j\tau(g_j^2)
 \le\sum_j \tau(h_{bj}^2)\le m.
$$

Initially $S=0$. Exactly $2m$ Bell pairs cross the cut at the target, so $S=2m\log 2$. Integrating (3) proves (1) for $m\ge1$. For $m=0$ it is trivial. This uses no estimate on the one-site terms beyond integrability.

## 5. Approximation and more general bottlenecks

For $m\ge1$ put $D=4^m$, the dimension of $A$, and $F=|\tau(U_p^\dagger U(T))|^2$. The target has all $D$ Schmidt coefficients equal. Let $0<a<1$. Project on $A$ onto the eigenvectors of the actual reduced state with probabilities greater than $D^{-a}$. This subspace has dimension at most $D^a$, so the target has norm at most $D^{(a-1)/2}$ on it. The actual vector has squared norm at most $S/(a\log D)$ on its complement, by summing the entropy terms there. Cauchy-Schwarz separately on the two pieces gives

$$
 \sqrt F \le D^{(a-1)/2}+
 \sqrt{\frac{2T\operatorname{arcosh}(2)\sqrt m}{a\log D}}. \tag{4}
$$

For example take $a=1/2$ for the claimed scaling. Every $o(\sqrt n)$ time family has overlap tending to zero for these targets.

The same rate argument applies on a graph. Group the crossing two-site terms by their endpoint $b$ on one fixed side, project out the one-site parts and denote the sum in each group by $K_b$. The differential is linear, so for each group the other sites on that side may be taken as its $C$. The Choi rate is bounded by

$$
 2\sum_b\operatorname{arcosh}(\dim b)
 \left(\sum_{j\sim b\ \mathrm{across}}\tau(g_{bj}^2)\right)^{1/2}.
$$

Here there is one term per unordered pair, combining repeated terms before projection. For a fixed propagator and an input pure-state ensemble with average physical state equal to the normalized identity, this also bounds the mean absolute entropy rate. Apply (3) sample by sample and use $\mathbb E\|K_b\psi\|\le\sqrt{\mathbb E\|K_b\psi\|^2}$. The average state remains the normalized identity.

## 6. Limitation of a pointwise rate bound

On the same Choi cut take $H=Z_b\sum_{j=1}^m Z_j$. Conditioning on the hub bit leaves two product vectors on $A$ with overlap $\cos^m(2t)$. The hub branches are orthogonal on the other side. Hence the two nonzero probabilities at small positive $t$ are $(1\pm\cos^m(2t))/2$. At $t=c/\sqrt m$ for fixed $c>0$,

$$
 \lim_{m\to\infty}\frac{\dot S}{\sqrt m}
 =2c\,e^{-2c^2}\log\frac{1+e^{-2c^2}}{1-e^{-2c^2}}>0 .
$$

This follows by differentiating the binary entropy and taking the elementary cosine limit. Thus the order of the uniform instantaneous Choi rate is sharp. This trajectory creates at most one bit across the cut. It does not show that a rate of this size can be sustained for a permutation.

## 7. Two endpoint estimates from the routing paper

These consequences concern the exponent questions raised by Devulapalli et al. in [Section VI, pp. 15–16](https://tsapps.nist.gov/publication/get_pdf.cfm?pub_id=958987#page=15). Write $L,B,R$ for the parts, with $B$ the separating set and $N_L\ge N_R\ge N_B\ge1$. Fix common controls and take the input pure-state ensemble on all physical sites to be a 1-design, i.e. with mean state equal to the normalized identity. In the coefficient convention of Eq. (37), each projected crossing interaction has at most nine Pauli coefficients of modulus at most one, so its normalized trace square is at most nine. By Section 5, integration and the triangle inequality,

$$
 \mathbb E|S_L(T)-S_L(0)|\le
 6\operatorname{arcosh}(2)\,T N_B\sqrt{N_L}. \tag{5}
$$

This gives $\delta=0$ in the average bound of Theorem 5. Interactions within either side can be arbitrary integrable controls. For routing, isolate $R$ with its references on the Choi cut, swap $R$ with $N_R$ qubits in $L$ and use the coefficient conversion with $R,L$ exchanged. Thus

$$
 T_{\rm worst}\ge\frac{\log 2}{3\operatorname{arcosh}(2)}
 \frac{\sqrt{N_R}}{N_B}
 \ \ge\ \frac{\log 2}{3\operatorname{arcosh}(2)}
 \frac{N_R}{\sqrt{N_L}\,N_B}. \tag{6}
$$

In particular this gives the exponent requested for Theorem 4 and Corollary 1. With the problem's operator norm cap per edge the factor three is unnecessary. These statements concern the full data space. They do not cover arbitrary initialized work spaces.

## 8. Near-maximal entanglement in square-root time

On the star the Choi entropy of the cut of Section 4 can reach $2m\log 2-\log 4-o(1)$ or more in $O(\sqrt m)$ time. Also, for a uniformly random product of $X$ eigenstates on all sites, mean entropy across the **physical** $m$-leaf cut can reach at least $m\log 2-\log 2-o(1)$ in that time under a common unitary. These two existence statements may use different controls.

Use $m\ge2$ leaves on side $A$ and $m$ other leaves on side $D$, leaving any spare leaf idle. In this section $A,D$ in Pauli strings refer to physical leaves only. Write a label modulo phase as $X^uZ^v$ with binary vectors $u,v$. For Pauli strings $P,Q$ and a unitary $V$ write $c_{QP}=\tau(QVPV^\dagger)$. Their squares sum to one over $Q$ for each $P$. The Choi purity on $A$ with its references is

$$
 4^{-m}\sum_{P,Q\ \mathrm{supported\ in}\ A}|c_{QP}|^2. \tag{7}
$$

Indeed its Pauli expectations are $\tau(QVP^{\mathsf T}V^\dagger)$, differing only in sign from $c_{QP}$. Expand the reduced state in the orthogonal Pauli basis. For the mean physical purity after $V^\dagger$ applied to uniformly random product $X$ eigenstates the corresponding formula is

$$
 2^{-m}\sum_{P\ \mathrm{supported\ in}\ A}
 \ \sum_{Q\ \mathrm{consisting\ only\ of}\ I,X}|c_{QP}|^2. \tag{8}
$$

Expand the output expectations of $P$. Only $I,X$ strings have nonzero diagonal in the input basis, and their signs are orthogonal under the input law. Both identities include the identity string.

### 8.1 A stage of pulses

In a $Z$ stage a pulse of duration $t$ uses
$$
 H=\sum_{j\in A\cup D}\epsilon_j B_b Z_j ,
$$
where the signs are independent fair signs and the hub direction $B$ is independently uniform on $X,Y,Z$. Use fresh randomness in each pulse. All pulse terms commute, have norm one and require no single-site terms. This describes a distribution over predetermined controls.

After sign averaging the squared coefficients evolve by a classical chain on Pauli labels. For one generator $R=B_bZ_j$, a commuting label is fixed, while an anticommuting label is multiplied by $R$ modulo phase with probability $p=\sin^2(2t)$. Indeed the cross term of each squared coefficient of a rotated pair is odd in the sign. Apply the rotations successively. Multiplication by one generator does not change commutation with the others. The eligible flips can thus be sampled independently conditional on the starting label and direction. For the general Pauli second-moment approach to purity see [Dahlsten, Oliveira and Plenio](https://arxiv.org/abs/quant-ph/0701125), with a different circuit law.

Start with $D$ trivial and any hub label. Let $k$ count the ones of $u$ on $A$. All $u$ labels stay fixed. Put $z=1-2p\in[0,1]$. Call a pulse active when the current hub label anticommutes with $B$. In an active pulse the $v$ bits on $D$ flip independently with probability $p$ each. In an inactive pulse they stay fixed.

The process tracking **only whether the hub is nonidentity** can be sampled without these outside coins. From a nonidentity label the chance of an active direction is $2/3$, and from the identity it is zero. In an active pulse multiplication by any power of $B$ leaves the hub nonidentity. In an inactive pulse its label is $I$ or $B$, toggled between the two by an odd number of flips among the $k$ source leaves. This has probability $(1-z^k)/2$ by binomial parity. Fresh uniform directions make the actual name of the nonidentity label immaterial. Thus the activity indicators and hub nonidentity flags admit a joint simulation independent of the coins used to toggle $D$, even though the actual hub Pauli can depend on these coins.

In two consecutive pulses with equal $p$, conditional on previous flags, the probability of at least one active pulse is at least $(1-z^k)/3$. Use the first pulse if the hub is nonidentity, or becoming nonidentity and then choosing an anticommuting direction if it starts trivial.

### 8.2 A choice of durations

Let $J=\lceil\log_2 m\rceil$. At level $j=0,\ldots,J$ use
$$
 p_j=\min(1/2,2^j/m),\qquad
 t_j=\tfrac12\arcsin\sqrt{p_j},\qquad
 L_j=\lceil200(j+1)m/2^j\rceil
$$
with $L_j$ pairs of pulses, each pulse of duration $t_j$. Since $\arcsin y\le\pi y/2$ on $[0,1]$, the time is $O(\sqrt m)$ by summing $(j+1)2^{-j/2}$ and the rounding errors. Write $z_j=1-2p_j$ and let $M_j$ count active pulses at level $j$. Conditional on the flags, the probability that all $D$ bits return to zero is

$$
 \left(\frac{1+\prod_j z_j^{M_j}}2\right)^m.
$$

Use $0^0=1$. For uniform $u$ on $A$ (allowing even an arbitrary initial hub given $u$), expand this power and apply the preceding conditional bound pair by pair. The return probability is at most

$$
 R_m=4^{-m}\sum_{k,l=0}^m \binom mk\binom ml
 \prod_{j=0}^J
 \left[1-\frac{(1-z_j^k)(1-z_j^l)}3\right]^{L_j}. \tag{9}
$$

Indeed every pair with at least one active pulse multiplies the term for $l$ by at most $z_j^l$.

We check $R_m\le(2+o(1))2^{-m}$. For $k\ge m/10$, $l\ge1$, use just level $j=\lceil\log_2(m/l)\rceil$. Then $1-z_j^k\ge1-e^{-1/5}$ and $1-z_j^l\ge1-e^{-2}$ (in the capped case $z_j=0$). Also $L_j\ge100l(1+\log(m/l))$. As $100(1-e^{-1/5})(1-e^{-2})/3>4$, the product is at most $(em/l)^{-4l}$. After multiplying by $\binom ml$ the sum over $l\ge1$ is $o(1)$ by the summable majorant $e^{-3l}$ and convergence for each fixed $l$. The $l=0$ term contributes one. The same estimate holds interchanging $k,l$. When both indices are below $m/10$, the entire unnormalized sum there is at most $\exp(2m h(1/10))=o(2^m)$, with $h(s)=-s\log s-(1-s)\log(1-s)$. This tail estimate follows by retaining the first terms of $(s+(1-s))^m$ and bounding their probability weights below by $\exp(-mh(s))$. The three regions give the stated bound.

### 8.3 From a return probability to entropy

For (7) choose $V$ as the $Z$ stage followed by an independent $X$ stage (interchange $X$ and $Z$ in the pulse). The input string in (7) is uniform on $A$, so $u,v$ are independent uniform vectors there. The first stage changes $v$ by an XOR mask independent of its initial value, since all transition rules ignore it. Even conditional on the hub, the first-stage $D$ labels and the mask, the new $v$ on $A$ remains uniform. The second stage cannot change $v$ on $D$. Thus return to support in $A$ requires first-stage return on $D$, which costs probability at most $R_m$. Given this event, $D$ starts the second stage trivial and the fresh source vector is uniform. Applying (9) again bounds the probability by $R_m^2$, even if the final hub restriction is dropped.

For (8) take only the $Z$ stage as $V$. For fixed $u$ and all transition coins the requirement of zero final $v$ on $A$ selects exactly one of the $2^m$ initial $v$ labels. This cancels the multiplicity in the sum (8). Dropping the hub restriction leaves at most $R_m$ for expected physical purity. Running the inverse is admissible by reversing the pulses and negating their Hamiltonians.

In each case some deterministic choice of controls has purity, or input-averaged purity, at most the indicated bound. Entropy dominates minus the logarithm of purity by Jensen's inequality, and $-\log$ is convex for the further average over inputs. This proves both claims. No choice is tailored to an unknown input. In (7) the references are only Choi indices and (8) uses physical product inputs. The signs and directions prove existence and require no resource state.

Near-maximal Choi entropy alone does not certify transport of named subsystems.

## 9. A direct obstruction for these controls

We check whether the construction might itself route the target. In fact any two stages of this form have squared normalized overlap at most $2^{-m}$ with the specified swap, regardless of duration. This holds for every sign realization.

Use $s=2m$ active leaves and suppress the idle factor. The $Z$ stage is diagonal on their standard basis with hub blocks $B_z$. The $X$ stage is diagonal in their Hadamard basis with blocks $A_x$. These blocks are unitary. In the mixed basis the matrix entries of the product and of the permutation respectively are
$$
 2^{-s/2}(-1)^{x\cdot z}A_xB_z,\qquad
 2^{-s/2}(-1)^{x\cdot Pz}I_b,
$$
where $P$ exchanges the two halves of the binary vector $z$. The amplitude of the normalized overlap is
$$
 \left|\mathbb E_{x,z}(-1)^{x\cdot(I+P)z}\tau_b(A_xB_z)\right|.
$$
Put $\widehat B_y=\mathbb E_z(-1)^{y\cdot z}B_z$. Cauchy-Schwarz for normalized trace and then for the $x$ average bound the **squared** amplitude by $\mathbb E_x\tau_b(\widehat B_{(I+P)^{\mathsf T}x}^\dagger\widehat B_{(I+P)^{\mathsf T}x})$. The binary map has rank $m$ since each exchanged pair gives one independent sum bit. Its image is sampled uniformly. The sum over the entire dual space is one by orthogonality of the characters and unitarity of the blocks. This proves the asserted $2^{-m}$ bound. It uses the two-stage form essentially. More alternations or other leaf controls lie outside this obstruction.

## References and scope

- D. Devulapalli et al., [Quantum Routing and Entanglement Dynamics Through Bottlenecks](https://doi.org/10.1103/7b1x-hjcy), PRX Quantum 7, 010310 (2026), Eq. (37), Corollary 1 and Sections V–VI. Their restricted lower bound has exponent $1/2-\delta$ for each fixed allowed $\delta>0$. Their free-particle routing construction has different degrees of freedom.
- K. Van Acoleyen, M. Mariën and F. Verstraete, [Entanglement rates and area laws](https://arxiv.org/abs/1304.5931), and M. Mariën et al., [Entanglement Rates and the Stability of the Area Law for the Entanglement Entropy](https://arxiv.org/abs/1411.0680), for the small incremental entangling problem. The relevant feature of (3) here is its dependence on the action of the interaction on the evolving vector. An operator norm of the whole crossing sum could grow linearly.
- [Huai-Ming Yu's problem proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/4738) specifies the full control class, gives the elementary lower bound one and the linear swap upper bound, and points to the preceding routing work.
- A. Stottmeister, [Sharp Quantum Entropy Mixing Rates and the Operator Layer Cake Theorem](https://arxiv.org/pdf/2609.39814), for an operator-norm entangling estimate and the conditional expectation comparison. We use the spectral second moment to keep the vector norm in (3).
- A. Lucas, [Quantum many-body dynamics on the star graph](https://arxiv.org/abs/1903.01468), for related star dynamics. O. C. O. Dahlsten, R. Oliveira and M. B. Plenio, [Emergence of typical entanglement in two-party random processes](https://arxiv.org/abs/quant-ph/0701125), for purity and Pauli dynamics.
