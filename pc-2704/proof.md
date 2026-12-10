# Topological indistinguishability and band width along gapped power-law paths

Denis Titov (Independent researcher), 10 December 2026. Written proof for mathematical review.

## Statement

Let $\Lambda_L=(\mathbb Z/L\mathbb Z)^D$, $D\ge2$, with spins of bounded finite dimension. Let $H_0$ have uniformly bounded finite-range interactions of bounded local strength. Suppose its lowest $m_L$ states, with projector $P_0$, satisfy exact local indistinguishability on sets of diameter at most $b_0 L$, for some $b_0>0$. Explicitly, $P_0 A P_0$ is scalar on $\operatorname{ran}P_0$ for each such observable. Consider

$$H(s)=H_0+s\sum_{i<j}v_{ij},\qquad \|v_{ij}\|\le J(1+d(i,j))^{-p},\quad 0\le s\le1.$$

Assume the gap from the lowest $m_L$ eigenvalues to the rest is at least $g>0$ along the entire path, uniformly in $L$. No bound on the width of the band along the path is used to prove the result. Write $P(s)$ for its projector, $w(s)=E_{m_L}(s)-E_1(s)$ for its width, and

$$I_b(s)=\sup_{\substack{A=A^*,\ \|A\|\le1\\\operatorname{diam}(\operatorname{supp}A)\le bL}}\ \inf_{c\in\mathbb R}\|P(s) A P(s)-cP(s)\|.$$

**Theorem.** For $p>2D$, each $0<b<b_0$ and each $0<\eta<p-2D$, uniformly for $s\in[0,1]$,

$$I_b(s)+w(s)\le C_{b,\eta}L^{-\eta}.$$

Here and below constants may depend on the gap, the local interaction bounds, the dimension and the fixed exponents. They are independent of $L,s,m_L$. The strict inequality in $b<b_0$ leaves space for an observable to acquire a tail under transport. One can use either graph distance or the maximum coordinate distance throughout the result. In the proof we measure buffers and block distances in the latter metric. Expanding an observable by a buffer of width $r$ increases its graph diameter by at most $2Dr$.

This answers the stated endpoint question for every $p>2D+2$ and also for $2D<p\le 2D+2$ under the same hypotheses. It is a sufficient threshold. The proof uses a gapped path as input and gives algebraic upper bounds on the splitting. It makes no assertion of optimality or of exponential splitting.

## 1. Cut the physical couplings first

Write $H_T(s)$ for the path retaining only bonds of length at most $T=\lfloor L^a\rfloor$, where $0<a<1$. A shell of radius $j$ has at most $C_D(1+j)^{D-1}$ vertices per center, including on the torus. Thus

$$e_L:=\sup_s\|H(s)-H_T(s)\|\le C L^D T^{D-p}. \tag{1}$$

Choose $(D+\eta)/(p-D)<a<1$. Then $e_L=O(L^{-\eta})$, and the min–max principle gives an external gap at least $g-2e_L\ge g/2$ for $H_T$ at all sufficiently large $L$. The same principle transfers a band-width estimate between the two Hamiltonians with error at most $2e_L$.

Their band projectors $P,P_T$ satisfy $\|P-P_T\|\le 2e_L/(g-e_L)$. For instance $X=(1-P)P_T$, viewed from $\operatorname{ran}P_T$ to $\operatorname{ran}(1-P)$, solves a Sylvester equation with right-hand side $(1-P)(H-H_T)P_T$. Its two diagonal self-adjoint operators, the restrictions of $H$ and $H_T$, have ordered spectra separated by at least $g-e_L$. Integrating the semigroups $e^{-t H|_{1-P}}$ and $e^{t H_T|_{P_T}}$ on either side of the right-hand side bounds $\|X\|$ by $e_L/(g-e_L)$. Interchanging the two high/low subspaces gives the same bound for $(1-P_T)P$, by comparison with the original gap via min–max. Adding proves the estimate. In particular, compressed-observable errors for normalized $A$ transfer with an additional $3\|P-P_T\|$ by choosing the scalar within $[-1,1]$. For the energies we use (1) on eigenvalues directly, avoiding an extensive factor from the full Hamiltonian norm.

It remains to prove that $I_b$ and $w$ for the *truncated path* decrease faster than every inverse power of $L$ despite its growing range $T$. In what follows $O(L^{-\infty})$ means that for each fixed $n$ there is a constant giving an $O(L^{-n})$ bound.

## 2. Two bounds on the range of each term in the spectral flow

Use the usual exact spectral-flow filter for gap $g/2$. Its time kernel $W$ is integrable, has all absolute moments finite, and its Fourier transform agrees, up to the generator sign convention, with the inverse transition frequency outside the gap. With the sign chosen to transport $P_T(0)$ to $P_T(s)$, the generator is a sum of filtered derivatives

$$G(s)=\sum_{i<j:\, d(i,j)\le T} A_{ij}(s),\qquad A_{ij}(s)=\int_{\mathbb R} W(t)\,e^{itH_T(s)}v_{ij}e^{-itH_T(s)}\,dt.$$

Only off-diagonal matrix elements between the band and its complement enter the projection transport equation. The gap above the band suffices even if there are crossings inside it. This is the finite-volume spectral flow of [Bachmann, Michalakis, Nachtergaele and Sims](https://arxiv.org/abs/1102.0842), also stated for an isolated spectral patch in [Teufel and Wessel, §4](https://arxiv.org/html/2507.03319v2#S4).

Let $E_Y$ denote the normalized partial trace on the complement, tensored with the identity there. It is also the average over unitary conjugations on the complement and is contractive. Write $X=\{i,j\}$ and $X(R)$ for its $R$-neighborhood. For any $D<\nu<p-D$ we have, uniformly in $s,L,T$,

$$\|A_{ij}-E_{X(R)} A_{ij}\|\le C_\nu \|v_{ij}\|(1+R)^{-\nu}. \tag{2}$$

Here is the precise use of the physical Lieb–Robinson bound. Choose $\nu<u<p-D$ and $\max\{\nu/u,(D+1)/(u+1)\}<\sigma<1$. The norm of $H_T$ in equation (5) of Teufel and Wessel with weight $(1+\operatorname{diam})^u$ and one support-size factor is uniformly bounded. For the pairs this is the convergent shell sum $\sum_r (1+r)^{D-1+u-p}$, and the finite-range terms contribute a uniform constant. Their Theorem 6, applicable to spins, bounds the commutator of the evolved $v_{ij}$ with **any** unit norm operator outside $X(R)$. The support prefactor is at most two. Apart from constants and $\|v_{ij}\|$, the bound is

$$e^{v|t|-R^{1-\sigma}}+(1+R)^{-\sigma u}|t|\{1+(v|t|)^{D/(1-\sigma)}\}.$$

Average the commutator over the exterior unitaries. Integrate the first term only up to $|t|=R^{1-\sigma}/(2\max(1,v))$, and beyond this use the trivial norm bound and the filter tail. The polynomial in the second term is integrable against $|W|$. This proves (2). [Physical-time bound, Theorem 6](https://arxiv.org/html/2507.03319v2#S3)

A second bound uses the actual finite range of $H_T$. The usual exponential commutator estimate with distance weight $e^{d/T}$ has a velocity parameter independent of $T$: every retained term has diameter $\le T$ for large $L$, and $\sup_x\sum_{Z\ni x}|Z|\|h_Z\|$ stays bounded. The kernel bound in the next section gives $C\|v_{ij}\|e^{v'|t|-R/T}$ before time integration. Splitting the integral at $R/(2T\max(1,v'))$ gives, for every integer $n>0$,

$$\|A_{ij}-E_{X(R)}A_{ij}\|\le C_n\|v_{ij}\|(1+R/T)^{-n}. \tag{3}$$

To decompose $G$, write each $A_{ij}$ as $E_{X(1)}A_{ij}$ plus the telescoping differences of $E_{X(R)}A_{ij}$ at dyadic radii $R=2,4,8,\ldots$, stopping as soon as $X(R)$ is the torus. Label a term by its anchor $i$ and radius $h=d(i,j)+R+1$. Its support lies in the ball of radius $h$ about $i$, including both endpoints. Denote the terms by $g_\lambda(s)$ with labels $x_\lambda,h_\lambda$. Equations (2) and (3) imply

$$\begin{aligned}
\sup_{x,s}\sum_{\lambda:x_\lambda=x,\ h_\lambda>l}\|g_\lambda(s)\|&\le C(1+l)^{-\nu} &&(l\ge0),\\
\sup_{x,s}\sum_{\lambda:x_\lambda=x,\ h_\lambda>l}\|g_\lambda(s)\|&\le C_n(l/T)^{-n} &&(l\ge4T+4).
\end{aligned} \tag{4}$$

For the first estimate split according to $d(i,j)>l/3$ or $R>l/3$ for large $l$. In the first part the sum of all dyadic norms on each bond is $O(\|v_{ij}\|)$ and summing bonds costs $O(l^{D-p})$. In the second part the dyadic series from (2) is $O(l^{-\nu})$ times a summable bond weight. For the second estimate all bonds have length at most $T$, so the large radius must come from $R$, and the dyadic series from (3) gives the stated bound. The two-center filter localization follows the approach of [Gong et al.](https://arxiv.org/html/1702.05368). The sums in (4) are indexed by the **anchor**, not by every site in the enlarged support.

## 3. A fixed-time locality estimate at a sequence of length scales

This step controls the large supports of filtered bonds. Suppose continuous spin interactions $g_\lambda(s)$ are supported within $h_\lambda$ of their anchors and satisfy the **first** estimate in (4) with $\nu>D$. Choose $1<q<\nu/D$. Define integers $l_{k+1}=\lceil l_k^q\rceil$ and $G_l=\sum_{h_\lambda\le l}g_\lambda$. There are constants $l_0,C_*,t_*>0$, independent of $L,k$, such that for $l=l_k\le L/8$, $|v-u|\le t_*$, any operator $A$ supported on $X$, and $r\ge0$,

$$\|\tau^{G_l}_{v,u}(A)-E_{X(r)}\tau^{G_l}_{v,u}(A)\|\le C_* |X|\|A\|e^{-r/l}. \tag{5}$$

Here $\tau_{v,u}(A)=U(v,u)^* A U(v,u)$. We prove (5) for all starting times and in either time direction. The following elementary bound works on sites or blocks, with any finite on-site Hilbert dimensions. If a generator $K=\sum_Z k_Z$ satisfies

$$M_c=\sup_{t,x}\sum_{Z\ni x}|Z|\|k_Z(t)\|e^{c\operatorname{diam}(Z)}<\infty,$$

then its evolution has localization error at most $2|X|\|A\|e^{2M_c|v-u|-cr}$ at distance $r$. To recall the proof, the commutator with an exterior unitary is bounded by the usual Duhamel chain expansion. An $n$-link chain of overlapping interaction supports is overcounted by choosing one site at each intersection, beginning in $X$ and ending outside $X(r)$. The single-link matrix is $K_t(x,y)=\sum_{Z\ni x,y}\|k_Z(t)\|$. Its row sum weighted with $e^{cd(x,y)}$ is at most $M_c$. The triangle inequality and row multiplication give at most $|X|e^{-cr}M_c^n$ for the endpoint sum. The ordered time integrals give $(2|v-u|)^n/n!$ using the uniform row bound at each time. The zeroth commutator vanishes for disjoint sets. Averaging over exterior unitaries gives the assertion. This argument also explains why there is no prefactor for the size of the exterior or the dimension of a block.

**Induction step.** Write $l=l_k$, $m=\lceil l^q\rceil\le L/8$. Tile each cyclic coordinate by intervals of integer lengths between $m$ and $2m$, giving rectangular blocks. Use maximum cyclic coordinate distance between block indices. For instance one can use $\lfloor L/m\rfloor$ intervals, distributing the remainder among them. A physical ball of radius $m$ about an anchor is within two block steps of its block. The sum of the norms of the new terms $l<h_\lambda\le m$ anchored in any one block is at most $C(2m)^D l^{-\nu}$.

Fix an evolution interval starting at $u$. Factor $U_{G_m}(t,u)=U_{G_l}(t,u)V(t,u)$. The generator of $V$ is the sum of

$$\widetilde g_\lambda(t)=U_{G_l}(t,u)^*g_\lambda(t) U_{G_l}(t,u),\qquad l<h_\lambda\le m.$$

For $t$ within $t_*$ of $u$, localize each such term on the concentric block balls $B_j$ of radius $j$ about its anchor block. The initial support has at most $(2m+1)^D$ sites. For $j\ge4$ its physical neighborhood of radius $(j-3)m$ lies in $B_j$, also across the periodic seam. Using (5) and contractivity gives

$$\|\widetilde g_\lambda-E_{B_j}\widetilde g_\lambda\|\le 2C_* (2m+1)^D\|g_\lambda\|e^{-(j-3)m/l}. \tag{6}$$

When $B_j$ covers the torus the left side vanishes. Fix the block distance weight $c=64$ and a number $A_0>2c+4$. The starting scale $l_0$ can be chosen so that $m/l\ge A_0+\log(2 C_*(2m+1)^D)$ at every step. This follows from $m/l\ge l^{q-1}$. Expand each dressed term into its expectation on $B_4$ and successive differences on $B_j$ for $j\ge5$. The first norm is at most $\|g_\lambda\|$, and each difference has norm at most $2\|g_\lambda\|e^{-A_0(j-4)}$ by (6). A fixed block can lie in such a $B_j$ for at most $(2j+1)^D$ possible anchor **blocks**. Each $B_j$ itself contains at most $(2j+1)^D$ blocks and has block diameter at most $2j$. Thus the weighted row norm of the interaction-picture generator on blocks satisfies

$$ M_{64}(V\text{ generator})\le C' m^D l^{-\nu}\sum_{j\ge4}(2j+1)^{2D} e^{128j-A_0(j-4)}\le1. \tag{7}$$

The last inequality holds after increasing $l_0$, since $qD<\nu$. All constants here can be chosen independently of the level. The block Hamiltonian contains the whole new shell, including terms near block boundaries. Terms from smaller scales were included exactly in the interaction picture.

To recover (5) at scale $m$, first approximate $U_{G_l}^* A U_{G_l}$ by its expectation on $X(r/3)$. Take all blocks $Y$ meeting this neighborhood. There are at most $C_D |X|(1+r/m)^D$ of them. For $r\ge24m$, set $j=\lfloor r/(8m)\rfloor$. Their $j$-block enlargement lies within $X(r)$, since the additional physical distance from a point of $X(r/3)$ is at most $2m(j+1)$. Evolve the approximation with $V$, apply the block bound with (7), and use contractivity once more to obtain the following upper bound for the error divided by $|X|\|A\|$:

$$2C_* e^{-r/(3l)}+4e^2 C_D (1+r/m)^D e^{-64\lfloor r/(8m)\rfloor}. \tag{8}$$

The factor two for the final expectation follows from $\|B-E_YB\|\le2\|B-B_Y\|$ whenever $B_Y$ is supported on $Y$. Choose $C_*$ at the outset large enough that $C_*\ge2e^{24}$ and $4e^{66}C_D(1+z)^D e^{-7z}\le C_*/2$ for every $z\ge24$. Enforce $m/l\ge12$ by the choice of $l_0$. The first term of (8) is then at most $(C_*/2)e^{-r/m}$ and the second is at most the same quantity. For $r<24m$, use the trivial $2\|A\|$ bound. This proves the induction step.

**Initialization and order of constants.** Choose $C_*$ first, then $l_0$ to meet (6), (7) and the growth conditions. The generator with $h_\lambda\le l_0$ has a finite site row norm $M_{1/l_0}$ independent of $L$: any participating anchor is within $l_0$ of the site, the support volume is $O(l_0^D)$, and (4) bounds the sum per anchor. Set $t_*\le1$ so small that $2e^{2M_{1/l_0}t_*}\le C_*$. The elementary site bound proves (5) at the first scale. The same $t_*$ works at every scale, because (7) bounds the new row norm by one. The freedom to use a short, fixed time at initialization avoids assuming a uniform velocity at the starting scale. The interaction-picture iteration is related to the multiscale construction for physical power-law Hamiltonians in [Tran et al.](https://arxiv.org/abs/2103.15828). Here its input is the anchor-summed tail (4) of an exact band-transport generator with many-site terms.

## 4. Choose the buffers and transfer both conclusions

Fix $a$ as in §1, $D<\nu<p-D$, then

$$1<q<\min(\nu/D,1/a),\qquad qa<b_1<1.$$

Let $l_*$ be the largest length in the sequence in §3 with $l_*\le L^{b_1}$. For all large $L$ it exists and $l_*\ge cL^{b_1/q}$, because $\lceil l_*^q\rceil>L^{b_1}$. Thus $l_*/T$ grows at least as a positive power of $L$, while $L/l_*$ also grows at least as a positive power. Equation (4), second line, gives

$$\sup_s\|G(s)-G_{l_*}(s)\|\le C_n L^D (l_*/T)^{-n}=O(L^{-\infty}). \tag{9}$$

The Duhamel formula for unitaries shows that replacing $G$ by $G_{l_*}$ throughout $s\in[0,1]$ costs $O(L^{-\infty})$ in global unitary norm. This step uses the finite physical cutoff $T$; the first, algebraic line of (4) by itself would not give (9).

For the retained evolution, split any parameter interval in $[0,1]$ into at most $M=\lceil1/t_*\rceil$ steps. At each step take a conditional expectation onto the preceding support enlarged by a buffer of radius $r_0=\lfloor L^{(1+b_1)/2}\rfloor$. The ratio $r_0/l_*$ grows at least as $c L^{(1-b_1)/2}$ and the total increase in graph diameter is at most $2DMr_0=o(L)$. Apply the maps in their composition order. All intermediate norms stay below $\|A\|$. From (5) the total error is bounded by $M C_* L^D\|A\|e^{-r_0/l_*}=O(L^{-\infty})\|A\|$. For large $L$ the resulting approximant has diameter below $b_0L$ when the starting support has diameter at most $bL$. Combining with (9), compress the approximant into $P_0$ and use exact local indistinguishability there. Conjugating back gives $I_b(P_T(s))=O(L^{-\infty})$, uniformly in $s$.

For the energy, each term of $H_T(s)$ fits into a region of diameter at most $bL$ for large $L$. The sum of the term norms is $O(L^D)$ by summability of the physical bonds and the local bound for $H_0$. The compression of each term differs from a scalar by $O(L^{-\infty})$ times its norm. Sum these scalars and errors. As $P_T(s)$ is a spectral projector, the width of its band is at most twice the resulting error, still $O(L^{-\infty})$. Transfer the band width by min–max and the observable error by the projector estimate in §1. Equation (1) proves the theorem. ∎

If the initial compression error on sets of diameter $b_0L$ is bounded by $\delta_L$, the same transport argument adds at most $\delta_L$ to the observable estimate and $C L^D\delta_L$ to the energy-width estimate. In particular, an exponentially small initial error gives the same stated rates.

## Independent shorter argument for $p>3D$

For this subrange choose $2D<\nu<p-D$. Group the anchored filtered terms from (4) by $H/2<h_\lambda\le H$, with $H$ running over powers of two. If a support in this group contains a given site, its anchor is within $H$ of that site, giving at most $C H^D$ anchors. Each support has at most $C H^D$ sites. Its norm summed at one anchor over this group is $O(H^{-\nu})$. Thus the unweighted site row norm including one support-size factor is bounded by $C\sum_H H^{2D-\nu}<\infty$, uniformly. At radius cutoff $l$ every retained diameter is at most $2l$, so the exponential row norm at weight $1/(2l)$ is bounded by $e$ times the same constant. The elementary site bound therefore gives (5) with $2l$ as decay length for the entire interval $[0,1]$, without the block induction. Take $T\ll l\ll L$ with both ratios separated by powers of $L$, use (9) and then the two transfers in §4. This gives the same rate for $p>3D$, including all $p>6$ in dimension two.

## Related results and scope

Gong et al. prove preservation of an area law and formulate the question about topological order. Teufel and Wessel provide the physical-time bound used here and a spectral-flow norm theorem with different power counting. We use their Theorem 6; uniform indistinguishability on regions of diameter proportional to $L$ does not follow just by taking a thermodynamic limit at fixed support. Tran et al. study [constraints on generating topological order by physical time evolution](https://arxiv.org/abs/2001.11509). Lapa and Levin prove [exponential splitting bounds for specific, weakly perturbed systems](https://arxiv.org/abs/2107.11396). Granet and Levin analyze [slowly decaying interactions in particular topological-qubit models](https://arxiv.org/abs/2512.02809). [Truncation estimates for local observables](https://arxiv.org/abs/2608.15576) treat related local comparisons. Here the growing physical cutoff, two estimates on the filtered terms, and block transport in (5) give a finite-volume conclusion for an entire gapped path and a macroscopic observable. The power in the resulting upper bound does not identify the actual asymptotic splitting of any particular material.

Recent work on distant perturbations and weak errors gives local stability for frustration-free systems under additional structure, including a $p>2D$ result for product ground states and their finite-depth circuit images. PC-2704 asks how a degenerate, locally indistinguishable subspace changes under an extensive perturbation along a uniformly gapped path. [Capel, Möbus and Schmidt-Brauns](https://arxiv.org/abs/2612.06286)
