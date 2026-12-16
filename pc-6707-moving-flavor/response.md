# The first dense-packet correction and the peak

Use the notation of [the fixed-density proof](proof.md). We derive a closed, inhomogeneous linear response whose error is $o(\epsilon)$ on every fixed time horizon when multiplied by $\epsilon$. No uniformity as the seed age goes to infinity is claimed. Time here and in the volume theorem is measured in units of the inverse self-interaction rate for each gas.

## 1. A uniform starting bound on correlations

First work in any finite box, $0\le t\le H_0$. Denote the exact marginal on distinct labels $S$ by $\rho_S$, the factorized solution by $b_S=\bigotimes_{i\in S}b_i$ and the initial product expectation by $\omega$. All matrix errors use trace norm. Write
$$
 {\cal L}_{ij}X=-i[P_{ij},X],\qquad {\cal K}_{ij}X=\operatorname{tr}_j{\cal L}_{ij}X .
$$
Both have induced norm at most two. A subscript omitted from a product is supplied by the other factors, always in the specified tensor slots. Constants below may depend on $H_0$.

For evolved norm-one observables on single spins $i$, (5) of the fixed-density proof gives influence at $j$ bounded by $C(1_{i=j}+\epsilon)$ and influence sum bounded by $C$. For the off-diagonal estimate iterate the positive integral bound. In any product with at least one off-diagonal matrix factor, use its entry bound $O(\epsilon)$ and the row and column sums for the other factors. The diagonal-only products do not reach another site.

For arbitrary operators $F,G$,
$$
 |\omega(FG)-\omega(F)\omega(G)|\le 4\sum_j\delta_j(F)\delta_j(G).
$$
Indeed integrate out sites successively with the product expectation. These contractions are commuting conditional expectations. At each step the difference between the product average and the product of averages is the average of the product of the two differences from that step's conditional expectations. Each norm difference is at most twice the site influence by first comparing with the Haar twirl at that site, and earlier contractions do not enlarge the influence. Telescoping gives the bound.

Apply this to one evolved Pauli and a product of the others, whose influence is bounded by the sum. Two distinct initial sites give a sum of products of influences of order $\epsilon$, by separating the first site and using the second influence sum on the complement. Iterating factorization gives $C k^2\epsilon$ for each Pauli coefficient on $k$ sites relative to the product of exact marginals. The Pauli expansion bounds the trace norm by $4^k$ times this estimate. For $k=2$ the one-body equation now differs from its factorized vector field on the exact marginals by $O(\epsilon)$. The field is uniformly Lipschitz in the supremum of one-body trace norms by the row sums. Gronwall from identical data gives $\sup_i\|\rho_i-b_i\|_1\le C\epsilon$. In particular
$$
 E_S=(\rho_S-b_S)/\epsilon,\qquad
 \sup_{|S|=k}\|E_S\|_1\le C k^2 4^k.                           \tag{8}
$$
This controls restarting the hierarchy. Assuming that all higher connected correlations already have the desired extra powers of $\epsilon$ would be unnecessary.

## 2. Response on the same finite graph

Define the zero-partial-trace source
$$
 R_{ij}={\cal L}_{ij}(b_i b_j)
       -{\cal K}_{ij}(b_i b_j)b_j-b_i{\cal K}_{ji}(b_i b_j).
$$
For distinct labels start $G_{ij}=0$, $U_i=0$ at time zero and solve
$$
\begin{aligned}
 \dot G_{ij}={}& (J_{ij}/\epsilon)R_{ij}\\
 &+\sum_{z\notin\{i,j\}}J_{iz}{\cal K}_{iz}(G_{ij} b_z+b_i G_{zj})\\
 &+\sum_{z\notin\{i,j\}}J_{jz}{\cal K}_{jz}(G_{ij} b_z+b_j G_{iz}),\\
 \dot U_i={}&\sum_{z\ne i}J_{iz}{\cal K}_{iz}
        (U_i b_z+b_i U_z+G_{iz}).
\end{aligned}                                                     \tag{9}
$$
The ordering of tensor factors is by labels, including in the second line with $G_{zj}$. Uniform boundedness in the supremum of trace norms follows directly from the row sums, $\max J_{ij}/\epsilon\le C$ and Gronwall. Set
$$
 A_S=\sum_{i\in S}U_i b_{S\setminus i}+
             \sum_{\{i,j\}\subset S}G_{ij} b_{S\setminus\{i,j\}} .
$$

**Claim.** For fixed $k$, $\sup_{|S|=k,t\le H_0}\|E_S-A_S\|_1=o(1)$ uniformly in box size as $\epsilon\downarrow0$.

Indeed the exact reduced hierarchy gives
$$
 \dot E_S=\sum_{\{i,j\}\subset S} J_{ij}{\cal L}_{ij}E_S+
 \sum_{i\in S,z\notin S}J_{iz}{\cal K}_{iz}E_{S\cup z}
 +\sum_{\{i,j\}\subset S}(J_{ij}/\epsilon)R_{ij} b_{S\setminus\{i,j\}} .
                                                               \tag{10}
$$
To check (9), insert $A$ into the exterior term of (10) for fixed $i,z$. A response wholly outside $\{i,z\}$ multiplies the derivative of the background at $i$. The terms $U_i,U_z,G_{iz}$ give the three terms for $\dot U_i$. For each other $j$ in $S$ the terms $G_{ij},G_{zj}$ give the two terms with ${\cal K}_{iz}$ in $\dot G_{ij}$. These exhaust the expansion. The last term of (10) is exactly the source. Terms at internal neighbors arising by differentiating $A_S$ have no $1/\epsilon$ apart from that source and cost at most $C k^4\epsilon$. The same bound holds for the internal commutator on $A_S$. Thus the residual at every fixed $k$ tends uniformly to zero.

Here is the continuation argument. Let $d_k$ be the supremum of the error norms at the current time for $k$ sites. The internal unitary evolution is trace isometric. Starting at $t_0$, Duhamel gives
$$
 d_k(t)\le d_k(t_0)+Ck^4\epsilon(t-t_0)+2k\int_{t_0}^t d_{k+1}(r)\,dr.
$$
For finite systems the exterior term terminates at the last site. After $m$ iterations over length $h$ the tail is bounded by
$$
 C(k+m)^2 4^{k+m}{k+m-1\choose m}(2h)^m
$$
by (8) and the bound on $A$. For $8h<1$ this tends to zero. First take $\epsilon\to0$ with $m$ fixed, then $m\to\infty$. This proves the claim on a first slice and then on a finite succession of slices using convergence at every fixed level on the preceding slice. Equation (10) also gives the first time derivative approximation at fixed $k$ using level $k+1$. Two time derivatives of the unscaled marginal differ from those of the product by $O(\epsilon)$ using (8), the differentiated equation and bounded incident sums of $|\dot J|$ and $\sup|\dot J|/\epsilon$.

## 3. Infinite space and continuous response

For the coefficient after both limits, replace a label by $(x,v)$ with $x$ the initial position. In (9) use
$$
 W_{iz}(t)=(1-v_i\cdot v_z)K(x_i-x_z+(v_i-v_z)t)
$$
for $J_{iz}/\epsilon$, and replace $\sum_z J_{iz}$ acting on a function by integration against $W_{iz}(t)\,d^3x_z\,d\lambda(v_z)$, with $\lambda$ the uniform measure on the $2B$ directions. Use (4) of the main proof at the streamed positions for $b_i$. Call this solution $U,G$ in continuous space. It is uniquely defined on bounded time intervals by Picard iteration in the supremum norm of bounded continuous matrix functions. For infinite volume at fixed $a$ first use the same construction with the infinite lattice sums and excluded coincident labels of (9).

The finite-box coefficients converge locally uniformly to the lattice ones, and the latter to the integral ones as $a\to0$. For details, the iteration series tail is bounded uniformly by a constant times the tail of an exponential by the uniform operator bounds. In a fixed iterate restrict every newly integrated initial position to distance at most $R$ from its parent. The discarded pieces tend to zero uniformly by the moment bound in Section 3 of the main proof, also for sums. For a fixed root or fixed pair, the restricted positions stay in a bounded region. On this region the kernel images converge uniformly to zero except the original copy. Then ordinary Riemann sums converge to the integrals, with a continuous cutoff if needed. Omitting finitely many coinciding labels costs $O(\epsilon)$ per integration. This also proves the limit for the source at distinct fixed root positions. Values of a continuous extension on coincidence sets of zero integration measure do not affect the integral equation.

Consequently after the volume limit the local density matrix has expansion
$$
                 \rho_i=b_i+\epsilon U_i+o(\epsilon).           \tag{11}
$$
For occupation the scalar response is $\operatorname{tr}(\sigma_z U_i)/2$. For squared coherence it is $S_{i,\perp}\cdot \operatorname{tr}(\boldsymbol\sigma_\perp U_i)/2$ with $S_i$ the mean-field vector. Both responses are real analytic in time and in the preparation parameter $T$ near each finite real pair. Indeed (4) has nonvanishing real denominator and extends locally analytically with uniform bounds in real spatial position, using the real sine and cosine components and their holomorphic extensions. The kernel has locally summable complex translates with the bounds of the main proof. The linear integral equation has locally analytic coefficients in the bounded-function norm, as follows also by Cauchy bounds on smaller disks. Picard iteration on finite segments yields analytic dependence. This is a statement about the linear responses. No analyticity in $T$ uniform in the volume of the initial many-spin wavefunction is required.

## 4. Lower bounds through the turnover

At zero time $U_i=\dot U_i=0$. From (9), the quadratic coefficient of $U_i$ is one half the integral of $W_{iz}(0)^2{\cal K}_{iz}R_{iz}(0)$. In Bloch coordinates this is exactly (6) divided by $\epsilon$ with the sum replaced by the corresponding integral. One way to verify the factor is to apply (10) twice at zero, when $E$ vanishes at every level. Thus for every $T\ge0$ the two scalar responses have nonzero quadratic coefficients by the strict signs on open offset sets in (6). For fixed $T$ they are nonzero except at isolated times and their norms in any positive-length window are strictly positive. Equation (11) gives $\Theta(\epsilon)$ in these norms after the volume limit.

Moreover each response restricted to $t=T$ is an analytic function of $T$. At $T=0$ the quadratic Taylor coefficient of this restriction is the preceding coefficient for the data with $u=3/37$, $q=0$. Indeed the constant and first-order terms in $t$ vanish for every $T$. Both quadratic coefficients are strictly nonzero, so the exceptional ages at the exact peak are discrete. Take the finite union over angles and the two observables. This gives generic ages even among arbitrarily small but *fixed* seeds. We have no uniform lower bound as $T$ becomes large.

Fix a nonexceptional $T>0$. By the first and second derivative estimates after (10), the limiting quantum occupation extremum near the mean-field turnover is unique there for small $\epsilon$, with time shift $O(\epsilon)$ by the nonzero curvature. The same holds for squared coherence. Their heights differ from their values at the unshifted time by $O(\epsilon^2)$ by Taylor's formula. The leading coefficients of the differences from the mean-field peak heights are therefore unchanged. On a fixed compact interval around $T$ with no other mean-field extremum, shrinking the neighborhood if necessary, uniform convergence excludes a competing maximum outside it for the conversion signal. The coherence amplitude itself has the same order of error near the peak since the mean-field amplitude there is positive.

This analysis separates the fixed-density volume limit from changing the number of packets in one interaction volume. It does not cover a seed tied to system size, late-time equilibration, or a derivation of a supernova angular distribution.
