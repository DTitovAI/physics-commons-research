# A surface error for the local translation-invariant gap hierarchy

Denis Titov · Independent researcher

**Theorem.** For every fixed chain in [PC-90208](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90208) there are finite model-dependent constants $C,n_0$ such that, for $n\ge n_0$,
$$
                   0\le \Delta-\gamma_n\le C/n .
$$
Here $0\preceq h\preceq I$ is a norm-one nearest-neighbor term, the infinite frustration-free ground state is unique among all ground states and has an injective matrix product representation, and $\Delta>0$ is the liminf of the first positive periodic energies. We use exactly the SDP in the question. No gap for open intervals, parent-Hamiltonian identity or finite-ring uniqueness is assumed. Nothing below uses algebraicity.

**Priority and increment.** [Qingyun Qian, submission 2283](https://github.com/OpenRSI-Foundation/physics-commons/issues/2283) gives a proof of convergence with error $O(\log n/n)$. Sections 1 and 2 below use the reduction and fixed-buffer estimate of [that proof, Sections 1–4](https://github.com/QingyunQian/OpenProblemHunter/blob/fac6b10fb2a901b7e827c17fc88b1abbe36e1096/problems/PC-090208-gap-sdp/proof.md). We include the argument to make hypotheses and normalization explicit. Our contribution is Sections 3–6. We extend a compatible family of gluing maps to isometries on the **whole** input, localize their changes one bond at a time and average the remaining ground-space loss over interval lengths. The energy overhead is bounded by a constant times the input energy density, independently of the interval length. We make no priority claim for convergence alone or claim that the new rate is optimal.

## 1. A common local state

Write $H_m=\sum_{j=1}^{m-1}h_j$ for an open interval, $H_L^\circ$ for a ring and $\Delta_L$ for its first positive energy. A density matrix $\rho$ on $n$ sites with equal first and last partial traces is called LTI. Thus every shorter interval has a marginal depending only on its length. Write $\rho_m$ for this marginal, use $\rho(X)$ for expectation, and set $e=\rho(h_1)$. With $g_n=h_1^2+\sum_{j=2}^{n-1}\{h_1,h_j\}$,
$$
 \gamma_n=\inf_{\rho\ {\rm LTI},\,e>0}\frac{\rho(g_n)}e,\qquad
 \frac{\rho(H_m^2)}{(m-1)e}\le \frac{\rho(g_n)}e+\frac{2}{m-1}
 \quad (2\le m\le n).                                      \tag{1}
$$
Indeed the sum of the positive cone and the space of $I\otimes Y-Y\otimes I$ is closed. In a convergent sequence the traces bound the positive summands, as the other summands have trace zero. The normalized dual tests are precisely the LTI states, and at $e=0$ the range of $\rho$ lies in the kernel of $h_1$, giving $\rho(g_n)=0$. Separation gives the first assertion. In $H_m^2/(m-1)$ the anticommutator at distance $j$ has aggregate coefficient $1-j/(m-1)$ for $j\le m-2$. At distances at least two the terms are positive. At distance one the absolute expectation is at most $2e$ by Cauchy–Schwarz and $h^2\preceq h$. This gives the second assertion, also at $m=2$.

For $L>2n$, use the translation average of a first positive periodic eigenstate. In the expectation of $(H_L^\circ)^2/L$, the product terms at cyclic distances $1,\ldots,n-2$ in both directions and the diagonal give precisely $\rho(g_n)$ on its marginal. All omitted products have nonnegative expectation. Dividing by $e=\Delta_L/L$ gives $\gamma_n\le\Delta_L$, hence $\gamma_n\le\Delta$.

## 2. A coarse defect bound and the ring limit

Use matrices $A^x$ of bond dimension $D$ in a gauge where the transfer map $\mathcal E(X)=\sum_x A^x X A^{x*}$ is unital and the invariant density of its dual is $\lambda=\operatorname{diag}(\lambda_i)>0$. In this gauge
$$
 \|\mathcal E^j(X)-I\operatorname{tr}(\lambda X)\|\le C\theta^j\|X\|,
 \qquad 0<\theta<1 .
$$
For clarity, the spanning condition makes a power strictly positivity improving by testing matrix elements on rank-one inputs. A positive definite eigenmatrix is obtained from a fixed point of the trace-normalized map on densities. No positive nonzero input can be killed. Conjugation by its square root and scaling give a unital map, then the dual has a faithful invariant density by the same argument. On Hermitian matrices of minimum zero and maximum one, a fixed positivity-improving power sends both the matrix and its complement uniformly above zero by compactness. This contracts spectral width by a fixed factor. The invariant mean fixes the scalar limit, and decomposition into Hermitian parts gives the estimate. Dimension one is immediate.

For a word $x$ of length $j$ let $A^x$ also denote the product. Set
$$
 W_j|a,b\rangle=v_j(a,b)=\lambda_b^{-1/2}\sum_{|x|=j}(A^x)_{ab}|x\rangle,
 \qquad v_{j+r}(a,c)=\sum_b\sqrt{\lambda_b}\,v_j(a,b)\otimes v_r(b,c).
 \tag{2}
$$
By the transfer estimate on matrix units, $\|W_j^*W_j-I\|\le C\theta^j$. The support projection $P_j$ of the ground state marginal is the range projection of $W_j$ by the faithful left and right weights. Hence $H_jP_j=0$. Longer supports lie in each shorter support extended by the identity. Write $Q_j=I-P_j$, $p_j=\rho(Q_j)$ on any $j$ consecutive sites. These probabilities are nondecreasing. Throughout, constants may increase and depend only on the fixed model.

Let $G_L$ be the periodic ground projector. The periodic trace vector is nonzero for all large $L$ by injectivity of $W_L$, and is annihilated by every ring term by cyclicity and (2). For fixed $j$,
$$
                         \|Q_j G_L\|\longrightarrow0.                    \tag{3}
$$
Otherwise normalized periodic ground vectors along a subsequence have positive limiting defect on the given window. Diagonal compactness of their reduced states on growing windows gives an infinite frustration-free state with this defect, contradicting uniqueness. A state annihilating all positive local interactions is a ground state by the local ground-state condition. Translation makes (3) independent of window position, and tensoring both operators with an auxiliary identity preserves the norm. In particular the gap is finite. For example take a single-site unitary of zero ground expectation (a cyclic shift in an eigenbasis of the one-site density, with $d\ge2$). Its compression to the periodic ground space tends to zero by the same compactness argument for expectations and polarization. Acting on a ground vector costs at most two in energy and leaves asymptotically unit weight outside that space.

Here is the fixed-buffer bound from Qian, in the form needed later. Fix $b$ large enough that $W_j^*W_j$ lies between $I/2$ and $2I$ for $j\ge b$. For $j+2b\le n$ and $j\ge2$,
$$
             p_j\le 2p_b+C((j-1)e+2p_{b+1}).                            \tag{4}
$$
Take the $j$-site center with adjacent buffers of length $b$. On their product support send the left and right vectors $v_b(a,i),v_b(t,d)$ to $v_\ell(t,i)\otimes|a,d\rangle$, preserving the center and making it a ring with the new segment of length $\ell\ge b$. Kill the orthogonal complement of the product support. By the Gram bounds the squared norm operator lies between $1/8$ and $8$ times that product projector. The center contributes at most $8(j-1)e$, and the new segment has no internal cost. Either seam term pulls back to an operator of norm at most 8 annihilating the corresponding enlarged buffer support $P_{b+1}$. Indeed (2) simply joins the first center site to the new right end, or the last center site to the new left end, with the same contraction weight. The opposite buffer complement is killed. Thus the seam cost is at most $16p_{b+1}$. The output weight on the center $Q_j$ is at least $(p_j-2p_b)/8$ by commuting the disjoint projections. By (3), this is a lower bound on the limiting inferior excited weight, as the output mass is bounded. Use the periodic gap inequality and take $\ell\to\infty$ to obtain (4).

For $s=b+1$ one has $p_s\le C e$ uniformly for $e>0$ and all sufficiently large $n$. Otherwise choose a sequence with $n\to\infty$ and $e/p_s\to0$. Take $j\to\infty$ slowly enough for $j e/p_s\to0$ and $j+2b\le n$. Then $1\le p_j/p_s\le C'$ by (4). The state $Q_j\rho_j Q_j/p_j$ has all internal bond energies $e/p_j\to0$ because $H_jP_j=0$, but has central defect $p_s/p_j$ bounded below by nesting. A local limit contradicts uniqueness again. In particular (4) yields
$$
                  p_j\le C j e \quad(1\le j\le n-2b).                   \tag{5}
$$
We will keep $b$ fixed. All ring limits below are taken at fixed $n$, fixed LTI state and fixed test length, before dividing by $e$.

## 3. Compatible extensions on both end buffers

In the following argument we **keep** the two physical buffers. Insert $\ell$ sites between the last and the first sites of an $m$-site input, and add an auxiliary label space $\mathcal A=\mathbb C^{D^2}$ on which no interaction acts. Let $S_k$ be the product of the two $P_k$ at the ends, with the identity on the middle understood. On these supported buffers define the raw map
$$
 T_k:\quad v_k(a,i)_{\rm left}\otimes v_k(t,d)_{\rm right}
       \longmapsto v_{2k+\ell}(t,i)_{\rm right,insert,left}
                              \otimes |a,d\rangle_{\mathcal A}.            \tag{6}
$$
Here and below reorderings are fixed by the physical sites. Maps with smaller buffers are extended by the identity on added inner sites. The output space for the two buffers is their full physical space tensored with $\operatorname{ran}P_\ell\otimes\mathcal A$. It contains the image of (6) and has dimension at least that of the two-buffer input. On $S_k$, uniformly for $\ell\ge b$,
$$
 \|T_k^*T_k-I\|\le C\theta^k,\qquad
                    T_k|_{S_{k+1}}=T_{k+1}.                             \tag{7}
$$
The first follows by comparing the input Gram matrix (two factors) with the output Gram matrix (one factor and an orthogonal label). The second is exact. Expanding the longer left vector on its last site and the longer right vector on its first site by (2) puts these two sites at the two ends of $v_{2k+\ell}(t,i)$ in cyclic order with precisely the concatenation coefficients. The outer labels $a,d$ do not change.

Take $k_0\ge b$ fixed and sufficiently large. There exist isometries $U_k$ on the full physical inputs of the two $k$-site buffers, with the indicated output space, such that
$$
 \begin{split}
 U_k(\operatorname{ran}S_k)&\subset
     \operatorname{ran}P_{2k+\ell}\otimes\mathcal A
       \quad\text{in right, insert, left order},\\
 \|U_{k+1}-U_k\|&\le C\theta^k,\qquad k\ge k_0.                          \tag{8}
 \end{split}
$$
Specifically, prescribe the polar isometry $V_k=T_k(T_k^*T_k)^{-1/2}$ on the supported subspace. It has the same image as $T_k$, differs from it by at most $C\theta^k$, and can be extended at $k_0$ by completing orthonormal frames. Given $U_k$, the isometries $W=U_k|_{S_{k+1}}$ and $V=V_{k+1}$ differ by at most $C\theta^k$ by (7). On the larger output space set
$$
                   B=VW^*+(I-VV^*)(I-WW^*).
$$
Then $BW=V$, $B^*V=W$ and $\|B-I\|\le3\|V-W\|$. Its polar unitary $B(B^*B)^{-1/2}$ sends $W$ to $V$ and is within $C\theta^k$ of $I$, by the scalar inverse square root bound on a fixed neighborhood of 1. Choose $k_0$ so this works uniformly. Postcompose the extended $U_k$ by this unitary. The estimate uses only errors of the two prescribed polar maps, so there is no accumulating error in the induction. This proves (8).

## 4. Energy overhead at fixed input length

Take $m$ in $[\lceil n/2\rceil,\lfloor3n/4\rfloor]$ and $R=\lfloor m/3\rfloor>k_0+1$, with $n$ sufficiently large. Let
$$
             \tau=Q_m\rho_m Q_m,\quad \operatorname{tr}\tau=p_m,
             \qquad \sigma=U_R\tau U_R^* .
$$
The input is subnormalized. We use $\tau(X)=\operatorname{tr}(\tau X)$ and similarly for $\sigma$. Every input bond has expectation $e$ in $\tau$. On any subinterval of length $j$, $\tau(Q_j)=p_j$ since $Q_j Q_m=Q_j$. In particular $\tau(I-S_k)\le2p_k$. We prove
$$
                   \sigma(H_{m+\ell}^\circ)\le (m-1)e+C e.                \tag{9}
$$

Every internal bond of the inserted segment has zero cost on the entire output. For either new seam bond $h'$ adjoining that segment take $A_k=U_k^*h'U_k$. It kills $S_k$ by (8). Its initial expectation at $k_0$ is at most $2p_{k_0}$. The self-adjoint difference $A_{k+1}-A_k$ kills $S_{k+1}$ by nesting and has norm at most $2C\theta^k$. Its absolute expectation is at most $4C\theta^k p_{k+1}$, since a self-adjoint operator killing a projection is supported on the complementary projection. By (5) summing these increments costs $O(e)$.

For a retained bond $h'$ between sites $d,d+1$ counted inwards from one end, with $1\le d<R$, denote the corresponding input bond by $h_{\rm in}$. Put $j=\max(k_0,d+1)$. The difference $A_j-h_{\rm in}$ kills $S_j$ since this bond is **inside** the buffer. Its norm is at most $C'\theta^d$. Indeed for $d\ge k_0+1$ the isometry $U_{d-1}$ acts on neither site, so $A_{d-1}=h_{\rm in}$, and two steps of (8) suffice. Finitely many smaller $d$ are covered by increasing $C'$. Thus the initial cost in absolute expectation is at most $2C'\theta^d p_j$. For $k\ge j$, the increments satisfy the same $4C\theta^k p_{k+1}$ bound as for the new seams. The total correction on the two sides is bounded by
$$
 C'' e\left(\sum_{d\ge1}(k_0+d+1)\theta^d+
                  \sum_{k\ge k_0}(k+1)^2\theta^k\right).
$$
This counts each increment on at most $2k$ retained bonds.

Two bonds join the final buffers to the untouched center. We do **not** require that $U_R$ preserve a longer vacuum at these bonds. Comparing with $U_{R-1}$ bounds each norm difference from the input bond by $2C\theta^{R-1}$, hence each expectation difference by $2C\theta^{R-1}p_m=O(e)$ by (5). All remaining bonds are unchanged. This proves (9). Conditioning on $Q_m$ was needed for this last estimate, even if $e$ is much smaller than $\theta^R$.

## 5. Loss to the periodic ground space

Let $G=G_{m+\ell}\otimes I_{\mathcal A}$. Write $P^{\rm mid}_{m-2j}$ for the ground marginal support on the untouched central interval, extended by the identity, and $Q^{\rm mid}_{m-2j}$ for its complement. Take $D_j=U_j-U_{j-1}$ for $k_0<j\le R$ and $D_{k_0}=U_{k_0}$. Set $a_{k_0}=1$, $a_j=C\theta^{j-1}$ thereafter. Then $\|D_j\|\le a_j$ and each $D_j$ intertwines observables in the untouched center, in particular both central projections. For the Hilbert–Schmidt norm this gives
$$
 \|G D_j\tau^{1/2}\|_2
 \le a_j\sqrt{p_m-p_{m-2j}}+
     \|G Q^{\rm mid}_{m-2j}\|\,a_j\sqrt{p_m}.                             \tag{10}
$$
Indeed the first square under the root is $\tau(P^{\rm mid}_{m-2j})$ by nesting. In the second term the middle projection is on the output, so (3) applies by adjunction. Every $j$ here is fixed during the ring limit. Summing (10), using $U_R=\sum_j D_j$, then applying weighted Cauchy–Schwarz, gives
$$
 \limsup_{\ell\to\infty}\sigma(G)
 \le A \sum_{j=k_0}^R a_j(p_m-p_{m-2j})
 =: L_m,\qquad A=\sum_{j=k_0}^\infty a_j<\infty .                          \tag{11}
$$
Here $\sigma(G)=\|G U_R\tau^{1/2}\|_2^2$, not a sum of probabilities of orthogonal events. No convergence of the isometries as $\ell\to\infty$ is needed.

Since $U_R$ is isometric, the output mass is $p_m$. Apply the periodic gap inequality to (9), take the ring limit at fixed $m,n,\rho$, and use (11). We obtain
$$
                          \Delta p_m\le (m-1)e+C e+\Delta L_m .           \tag{12}
$$
If $L_m>p_m$ the inequality is automatic. Otherwise the liminf of the product of the nonnegative gap and excited weight is at least $\Delta(p_m-L_m)$.

## 6. Averaging removes the logarithm

Use the **same** LTI state at all these test lengths. Let $a=\lceil n/2\rceil$, $b'=\lfloor3n/4\rfloor$. For each fixed $j$ the retained indices $a\le m\le b'$ with $3j\le m$ form a final interval, possibly empty. Monotonicity and cancellation of the two shifted sums give
$$
 \sum_{\substack{a\le m\le b'\\3j\le m}}(p_m-p_{m-2j})\le 2j p_{b'} .
$$
Equivalently each nonnegative increment of $p$ appears at most $2j$ times. By (5) and $\sum_j j a_j<\infty$,
$$
                     \sum_{m=a}^{b'}L_m\le C n e .
$$
There is a test length $m\ge n/2$ with $L_m\le C e$. It may depend on $\rho$. Equation (12) then gives $\Delta p_m\le(m-1+C_*)e$ with a uniform $C_*\ge0$.

Finally $Q_m H_m=H_m$ implies $((m-1)e)^2\le p_m\rho(H_m^2)$. In particular $p_m>0$ for $e>0$. By (1),
$$
 \frac{\rho(g_n)}e
 \ge \frac{\Delta(m-1)}{m-1+C_*}-\frac2{m-1}
 \ge \Delta-\frac{\Delta C_*+2}{m-1}.
$$
Taking the infimum proves the theorem. The window choice occurs solely in a lower bound on every dual ratio, without modifying the SDP. Compactness in (5) makes the starting scale and the prefactor nonconstructive. No error certificate with a known model-independent numerical constant is asserted.
