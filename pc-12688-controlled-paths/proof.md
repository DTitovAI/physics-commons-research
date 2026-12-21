# Thermal learning on classically controlled quantum paths in arbitrary lattice dimension

**PC-12688 | Denis Titov | Partial result**

## 1. The class and the guarantee

In the bounded-degree Pauli dictionary of [PC-12688](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12688), suppose a known partition of the qubits into controls and ordered paths is supplied. The spatial dimension is arbitrary and fixed. Path steps have bounded length. Use canonical unsigned Pauli strings, with no duplicated parameter up to sign.

* Each control appears only by $Z$ (or in a known local basis).
* After deleting controls, each remaining nonidentity string lies in an interval of bounded length of **one** path. Paths are disjoint. Pure control terms are allowed.
* All the original bounded geometry, degree, weight and coefficient assumptions hold. There is no bound on path length, control correlation length, or the number of paths linked via the controls.

For $\beta\ge1$, $0<\epsilon,\delta<1$, all coefficients can be recovered to simultaneous error $\epsilon$ with probability at least $1-\delta$ using
$$
 \widetilde O(e^{O(\beta)}\epsilon^{-2}\log(2n/\delta))\quad\text{copies},\qquad
 \widetilde O(n e^{O(\beta)}\epsilon^{-2}\log(2n/\delta))\quad\text{total time}.
$$
The suppressed factors are polynomial in $\beta,\log(2/\epsilon),1+\log\log(2n/\delta)$. Measurements are products of one-qubit measurements, including for the whole coherent support under the stricter interpretation in [challenge 2916](https://github.com/OpenRSI-Foundation/physics-commons/issues/2916). Path order and the dictionary use ordinary indexed lattice input. A known bounded-depth bounded-range circuit reducing a dictionary to this class by a signed Pauli permutation can also be applied to each copy first, with bounded light cones.

For example, alternate control rows and quantum rows on a square lattice. Include a two-dimensional Ising network on the controls (vertical range two), quantum $XX,ZZ,X,Z$ interactions and fields along rows, and controls multiplying fields and bonds in both neighboring rows. The interaction graph need not have bounded width. The conditional quantum Hamiltonians can be noncommuting and depend on the entire observed control word. The same controls may affect multiple rows. We never require weak couplings or decay in the joint control law. Generic noncommuting patches extending in two directions remain open.

## 2. Inputs and conditional variables

We use three one-dimensional results of [Kim and García-Pintos, arXiv:2612.29316](https://arxiv.org/abs/2612.29316) (KGP). The transfer below is conditional on these preprint results. For distinct nonidentity bounded-span Pauli words $P_a$ with coefficient magnitudes bounded by a constant $b_0$, put $K(u)=\sum u_a P_a$, $\mu_a(u)=\operatorname{Tr}P_a e^{-\beta K}/\operatorname{Tr}e^{-\beta K}$. We use:

1. The Hessian $M=\nabla_u^2\log\operatorname{Tr}e^{-\beta K}=-\beta\nabla_u\mu$ satisfies $M\succeq e^{-C\beta} I$ and $\max_a\sum_b |M_{ab}|\le e^{C\beta}$ (Theorems S5 and S8). This also holds for their direct sums.
2. Each $\mu_a$ can be replaced to precision $h$ by its open-window expectation on a predetermined path interval of length at most $C e^{C\beta}(\beta+\log(2/h))^2$ (Lemma S13). Cuts can be placed with fixed padding around the target, truncated at real ends, by the boundary interpolation proof there.
3. At any fixed $p>0$ these moments can be computed deterministically to precision $h$ in total time $O(m' e^{O(\beta)}h^{-p})$ on a path of length $m'$ (Theorem 3 and its finite-precision proof). On one padded interval the same bound has the interval length in place of $m'$.

Rescale by $b=\max(1,b_0)$ and inverse temperature $\beta b$, divide Hessian bounds by $b^2$, pad any missing bounded-span strings by zeros and take a principal submatrix as needed. The intervals can be treated as short chains with their original couplings. All constants below may depend on fixed dictionary bounds. We use $p=1/2$.

Measure **all** controls on each sample. Write $z_i=\pm1$ and $\chi_S(z)=\prod_{i\in S}z_i$. The resulting quantum conditional Gibbs Hamiltonian is
$$
 H(z)=J(z)I+K(u(z)),\qquad J(z)=\sum_{S\ne\varnothing} j_S\chi_S(z),
 \quad u_a(z)=\sum_{S\in\mathcal S_a} x_{aS}\chi_S(z).
$$
Here $a$ labels the distinct residual nonidentity strings, $K$ is the sum on paths, and $x,j$ are unknown. A superscript $*$ denotes true coefficients. Each family $\mathcal S_a$ has at most $q$ members (use a single site in the support of $P_a$), and involves a bounded number of control bits. Thus $|u_a|\le q$ throughout the parameter box. Write $u(z)=B_z x$, where $B_z$ has disjoint rows of signed features. Different original strings collapsing to the same quantum word must be grouped.

Let $\pi$ denote the **true** control distribution, proportional to $e^{-\beta J^*(z)}\operatorname{Tr}e^{-\beta K(u^*(z))}$. A single bit flip changes $H(z)$ in norm by at most $2q$, so the absolute conditional log odds are at most $2q\beta$ by log partition interpolation. Each prescribed pattern of $b'$ fixed bits has probability at least $(1+e^{2q\beta})^{-b'}$, even given any disjoint subset, by sequential conditioning and averaging. For any fixed set of distinct Walsh features on a bounded union of bits this and uniform Walsh orthogonality give
$$
 \mathbb E_\pi\left(\sum_S v_S\chi_S(z)\right)^2\ge e^{-C\beta}\sum_S v_S^2.
 \tag{1}
$$
There is no lower bound required on the probability of a full word.

## 3. Learning the quantum terms

Use independent uniform single-qubit Pauli settings on path qubits. For each $P_a$, multiply its matched outcome product by $3^{|P_a|}$, with zero for a mismatch, to obtain $Y_a$. Then $\mathbb E[Y_a\mid z]=\mu_a(B_z x^*)$ with $|Y_a|\le3^w$. We use the population score
$$
 F(x)=\beta\mathbb E[B_z^\top(Y-\mu(B_z x))].
$$
The expectation is always under the data law. Thus $F(x^*)=0$ and $\nabla F=\mathbb E B_z^\top M(B_z x)B_z$. Section 2 and (1) give
$$
 m I\preceq\nabla F\preceq L I,\qquad m=e^{-O(\beta)},\quad L=e^{O(\beta)}.
 \tag{2}
$$
For the lower bound, apply (1) separately on each row after the conditional bound. For the upper bound use $\|B_z\|^2\le q$. This isolates the learning curvature from any long-range control susceptibility.

We describe an approximate projected iteration. Section 5 implements it using fresh batches at every step. Put $\alpha=1/L$ (a smaller reciprocal power of two within a factor two works). Starting at zero, update by clipping $x-\alpha\widehat F(x)$ to the box. With simultaneous high probability,
$$
 \|\widehat F(x^t)-F_W(x^t)\|_\infty\le h,\qquad
 \sup_x\|F_W(x)-F(x)\|_\infty\le h,
 \tag{3}
$$
where $F_W$ uses window moments or deterministic window approximations with spatial dependency radius $W\le e^{C\beta}(\beta+\log(2/h))^C$. Indeed section 2 applies with tolerance $h/(C\beta)$ and a bounded step in a path is a bounded displacement in the lattice. The data law does not depend on the trial $x$. In particular $F_W$ is a local function of **trial coefficients** even if drawing the controls involves long-range correlations.

**From Euclidean contraction to simultaneous coordinate accuracy.** We give the locality argument because a plain global Euclidean bound can introduce an extra $\log n$ in time. Fix a coordinate anchored to a site of its residual Pauli. Enlarge $W$ by a constant for dictionary diameters. Freeze everything outside a ball $U$ of radius $(T+1)W$ at the true values, initialize inside at zero, and iterate using the same deterministic $F_W$ with the same **realized additive errors** $e^t=\widehat F(x^t)-F_W(x^t)$ inside. This is a comparison for analysis. No fresh concentration for a fictitious trajectory is needed. By induction the two trajectories coincide at time $t$ for coordinates at distance at most $(T+1-t)W$ from the anchor. The number $M_U$ of inside coordinates is bounded by $C(1+(T+1)W)^D$.

With the exterior fixed, (2) still holds for the principal Hessian. The exact projected step contracts Euclidean distance to the truth by $1-\alpha m$ by integrating the Hessian along the line segment and using nonexpansiveness of clipping. Both errors in (3) contribute at most $2\alpha h\sqrt{M_U}$ per step. Hence the final error at the anchor is bounded by
$$
 \sqrt{M_U}\big(e^{-\alpha m T}+2h/m\big).
 \tag{4}
$$
For a target $s\in(0,1)$ write $u_0=1+\beta+\log(2/s)$. Take $h=s e^{-C_1\beta}u_0^{-C_1}$ and $T=\lceil C_2 u_0/(\alpha m)\rceil$. Indeed $W\le C(1+C_1)^C e^{C\beta}u_0^C$, whence $\sqrt{M_U}\le C(1+C_1+C_2)^{C'}e^{C'\beta}u_0^{C'}$ for fixed exponents independent of $C_1,C_2$. Taking both sufficiently large, e.g. equal and large, gives (4) at most $s$ for all anchors. Rounding before clipping can be absorbed by reserving an additive score tolerance in (3). This argument also applies when the actual lattice is smaller than the comparison ball.

## 4. Recovering the control Hamiltonian

The measured $z$ law need not itself be a bounded-range Ising model. Quantum free energy must be included. For control $i$ write $y=z_{\ne i}$, define $\phi_i(y)=(\chi_{S\setminus\{i\}}(y))_{S\ni i}$ over pure control terms, and let $v_i$ collect their coefficients. Skip empty lists. Write $K_\pm=K(B_{(\pm,y)}x)$, $\Delta K=K_+-K_-$. Only $O(q)$ terms differ, $\|\Delta K\|\le2q$. For trial $x$, put
$$
 D_i(x,y)=\log\frac{\operatorname{Tr}e^{-\beta K_+}}{\operatorname{Tr}e^{-\beta K_-}}
 =-\beta\int_0^1\langle\Delta K\rangle_{K_-+t\Delta K}\,dt.
 \tag{5}
$$
The exact conditional probability for $z_i=+$ uses the true values in
$$
 p_i(v,x,y)=\sigma(-2\beta v\cdot\phi_i(y)+D_i(x,y)),\qquad
 \sigma(l)=1/(1+e^{-l}).
$$
In particular the correction is independent of all trial pure-control coefficients. It is uniformly Lipschitz in $x$ with constant $e^{O(\beta)}$ in the infinity norm. To see this in (5), the changing vector of coefficients of $\Delta K$ has bounded support and $1$-norm change at most $2q\|x-x'\|_\infty$. Along the interpolation every input coefficient changes by at most $q\|x-x'\|_\infty$. Apply the absolute row bound for $-\beta\nabla\mu$ in section 2. This avoids a sum over the system volume.

For each $i$ minimize the conditional binary log loss with the fitted quantum parameters $\widehat x$, using its population gradient
$$
 G_i(v;\widehat x)=-2\beta\mathbb E_\pi[\phi_i(y)(p_i(v,\widehat x,y)-{\bf1}_{z_i=+})].
$$
At $v=v_i^*$ and $x=x^*$ it vanishes. For any trial in the box the absolute logit is at most $4q\beta$. Hence the Hessian $4\beta^2\mathbb E[\phi_i\phi_i^\top p_i(1-p_i)]$ has eigenvalues between $m_c=e^{-O(\beta)}$ and $L_c=e^{O(\beta)}$ by (1). The score changes by at most $C_x s$ in Euclidean norm from using $\widehat x$ with error $s$, where $C_x\le e^{O(\beta)}$. Choose $s\le\epsilon\min(1,m_c/(4(1+C_x)))$, taking equality for the time bound. Use fresh batches with Euclidean score error at most $m_c\epsilon/4$. A clipped iteration of step $1/L_c$ compared to the **true** gradient then has error at most
$$
 \sqrt q(1-m_c/L_c)^t+(C_xs+m_c\epsilon/4)/m_c .
$$
Thus $e^{O(\beta)}O(\log(2q/\epsilon))$ steps suffice. Pick any incident estimate for each shared $j_S$. All sites can use the same copies at each step.

To evaluate (5) for a single word to additive accuracy $a\in(0,1]$, use a uniform midpoint grid of $O((1+\beta)^2/a)$ points. The derivative of the integrand including the prefactor is bounded by $2\beta^2\|\Delta K\|^2$ by the Duhamel formula and Schatten Hölder applied to the Gibbs powers, so even the first-order quadrature error bound suffices. Each point uses a bounded number of local moments to precision $c a/(1+\beta)$ by sections 1–2. This gives cost per site at most
$$
 e^{O(\beta)}\operatorname{poly}(\beta,\log(2/a)) a^{-3/2}.
$$
Rescale $a$ by a polynomial factor in $\beta$ to evaluate the full sample gradient. Crucially the cost exponent is **less than two**.

## 5. Simultaneous estimation without a full-precision solve on every copy

A naive average paying the section 4 precision cost for every sample misses the requested time. The following multilevel estimator uses the same control word for both resolutions of each difference. At a fixed iterate, let $g$ be a single-coordinate random score in either stage. Deterministic approximations $g_\ell$ at tolerance $2^{-\ell}$ exist uniformly for each measurement record by sections 2 and 4, with cost at most $e^{O(\beta)}\operatorname{poly}(1+\beta+\ell)2^{3\ell/2}$ per coordinate. Include the observed outcome term exactly or to the same precision. The law of measurements for the next batch is the original law conditional on the previous iterates.

For requested coordinate error $a\le1$, take $J=\lceil\log_2(4/a)\rceil$. Estimate $\mathbb E g_J$ as the sum of the sample means of $g_0$ and $g_\ell-g_{\ell-1}$ for $1\le\ell\le J$. The latter are bounded by $3\cdot 2^{-\ell}$ pointwise, the former by $C(1+\beta)$. For $N$ an upper bound on all coordinate-step pairs, use at level $\ell$
$$
 S_\ell=\left\lceil C(1+\beta)^2 (J+1)^2 a^{-2}2^{-2\ell}\log(4N(J+1)/\delta)\right\rceil
$$
fresh copies shared across coordinates. Hoeffding and a union bound conditional at each step give all level errors at most $a/(2(J+1))$ simultaneously with failure probability at most $\delta$ overall (increase $N,J$ to common bounds for the two stages). The bias is at most $a/4$. In section 3 take $F_W=\mathbb E g_J$ with these deterministic window algorithms, so (3) holds, including the deterministic bias. In section 4 use $a$ at most the desired Euclidean tolerance divided by $\sqrt q$. Reserve a fixed fraction for rounding. Independence across sites is unnecessary.

Summing costs over levels uses $\sum_\ell 2^{-\ell/2}<\infty$ and $\sum_{\ell\le J}2^{3\ell/2}=O(a^{-3/2})$ for the ceilings. This gives $O(a^{-2})$ up to the displayed exponential, logarithmic and polynomial factors for both copies and per-site time. One may use separate padded windows for each requested moment. Their lengths cost only $e^{O(\beta)}\operatorname{poly}(1+\beta+J)$. The tolerances in sections 3–4 obey $a^{-1}\le\epsilon^{-1}e^{O(\beta)}\operatorname{poly}(1+\log(2/\epsilon))$. The iteration counts have the same bound **without** the $\epsilon^{-1}$. Since $N\le n e^{O(\beta)}\operatorname{poly}(1+\log(2/\epsilon))$, the union logarithm is within the claimed factors. All copies require only linear work for readout and bounded-degree feature construction.

As usual use indexed word RAM for lattice addresses. For explicit numeric accounting, take dyadic precision with $O(\beta+\log(2/a)+1)$ fractional bits for the outer parameters, scores and step sizes, increasing constants to make rounding before projection smaller than $\alpha a/16$ or its classical analogue. Lipschitz bounds above absorb score-input errors. Accumulators need an additional $O(\log\max_\ell S_\ell)$ bits, polynomial in the allowed factors. For known $\beta$ approximated numerically, conditional moments have derivative bounded via section 2 applied to scaling $K$, and (5) has the same $e^{O(\beta)}$ derivative bound. Thus a comparable precision suffices. KGP section S3.2.6 accounts separately for internal window precision and contraction costs. The remaining elementary functions on $O(\beta)$-size logits can be evaluated to dyadic accuracy by Taylor expansion and division at polynomial overhead.

## 6. Relation to previous methods and limits

[Chen, Anshu and Nguyen](https://arxiv.org/abs/2504.02706) study learning by local thermal constraints. [Yang](https://arxiv.org/abs/2611.01520) gives the desired temperature, sample and time scales with growing coherent regions for general lattices. KGP already achieves product measurement learning in 1D. The contribution here is the extension via random conditional paths, a curvature bound after pooling words, a correction for induced quantum free energies, and the simultaneous cost argument. The product measurements require neither rare whole-word repetitions nor a coherent stationarity test. The classical control law may be highly correlated. The locality in (3) is with respect to the conditional trial, not spatial mixing of that law.

If controls are absent the classical stage is empty. If only controls are present the quantum stage and (5) are empty. For general genuinely multidirectional quantum interactions, an equally efficient local conditional moment routine and controlled sensitivity are missing. This work neither proves nor rules out a separation in that setting.
