# A spatial kernel recursion with correlated Haar images and a sharp small-noise threshold

## 1. Model and answer to [PC-5492](https://openrsi.foundation/openrsi-physics/commons/p/PC-005492/)

Use $G=(\mathbb R/\mathbb Z)^2$ with additive notation. Write a site's two angles also as complex numbers $(z,w)$ of modulus one via $x\mapsto e^{2\pi i x}$. Zero in angle coordinates corresponds to $(1,1)$. Level $n\ge0$ is a field in $E=G^{\mathbb Z^2}$, at locations $2^{-n}i$ and times $2^{-n}m$, with $i\in\mathbb Z^2$ and $m\ge0$ integral. Give all countable products the product topology. Fix $0<\alpha<1/3$, write $e_1,e_2$ for the unit lattice vectors, and use the following fixed, finite stencils:
$$
 r_i=\alpha\,\mathrm{Re}(w_i+w_{i+e_1}+w_{i+e_2}),\qquad
 (CU)_i=\left(\frac{z_i+r_i}{1+r_i z_i},w_i\right),\qquad D=C^{-1}.
$$
To compute $D$ replace $r_i$ by $-r_i$ using the unchanged $w$ field. In angles define
$$
 (SU)_i=A U_i+U_{i-e_1}+U_{i-e_2},\quad
 A=\begin{pmatrix}2&1\\1&1\end{pmatrix},\quad
 (BV)_i=\sum_{h\in\{0,1\}^2} V_{2i+h},\quad F(U,V)=C(SU+BDV).
$$
Thus interactions enter before and after child aggregation. On deterministic initial fields $U_{n,0}=a_n$, update
$$
 U_{n,m+1}=F(U_{n,m},U_{n+1,2m})\quad(n<N),\qquad
 U_{N,m+1}=C(SU_{N,m})+\xi_{m}.
 \tag{1}
$$
The noise is added **in the physical angles**. Its values are independent over sites and ticks, identically distributed within a run with distribution $\mu_N$ on $G$. There is no other randomness. Take higher levels zero at positive integer times in the truncated kernel. All maps are local, the faster levels evolve autonomously, and a finite list of coordinates at finite depth uses finitely many inputs.

Let $Q_\delta$ be the product of two uniform arcs of width $\delta$ centered at zero in turns. Suppose
$$
 \mu_N\ \ge\ \epsilon_N Q_{\delta_N},\qquad
 0<\epsilon_N,\delta_N\le1,\qquad
 4^N\epsilon_N\delta_N^2\longrightarrow\infty .
 \tag{2}
$$

**Theorem.** Let $H$ be independent site Haar measure on $E$ and $\nu=C_*H$. From every deterministic input the unit-time kernel converges on finite projections in total variation, uniformly in the input, to
$$
 K_*(a)=\delta_{F(a_0,a_1)}\otimes \nu^{\otimes\{1,2,\ldots\}} .
 \tag{3}
$$
This is a fixed point of the closed cutoff recursion below. All finite space–scale–time laws have a common limit for the class (2). At level zero and time two the field has law $\nu$ with connected correlation $\alpha^2/2$ between the real parts of the first components of any axial nearest neighbors. For $\mu_N=(1-\epsilon_N)\delta_0+\epsilon_N Q_{\delta_N}$ the divergence in (2) is also necessary for this selection, even starting at zero. Here $\delta_0$ in a measure denotes unit mass at zero. Pure squares with width $2^{-N/2}$ already give uniformly vanishing individual perturbations.

## 2. Renormalization and spatial rescaling

Write $s(a)_n=a_{n+1}$, retaining the integer site labels. This dilates old positions and time by two so the old level one becomes a unit mesh. Set $J_a(b)=(F(a_0,a_1),b_0,b_1,\ldots)$. For any fixed microscopic law $\mu$, let $K_N^\mu$ act on the common infinite space, discarding inactive levels. Exactly
$$
 K_{N+1}^\mu(a)=(J_a)_* (K_N^\mu)^2(sa)=:(\mathcal R K_N^\mu)(a).
 \tag{4}
$$
Indeed level zero uses only the initial fields. The remaining levels take two steps in rescaled time with fresh noise in the second step. The base kernel outputs $C(Sa_0)+\xi_0$ and zero higher fields. For varying noise take $\mathcal R^N K_0^{\mu_N}$, keeping the same law throughout those $N$ iterations.

If $V$ has law $\nu$, then $BDV$ has law $H$ by disjoint child blocks. Consequently $F(U,V)$ has law $\nu$ conditionally on any independent $U$. Two steps of (3) give independent $\nu$ on **all** levels, proving both fixedness in (4) and the time-two claim at the kernel level.

## 3. Uniform mixing of the last reachable noise

We first give a local smoothing estimate. Addition of $k$ independent uniform arcs of common width $b\in(0,1]$ in turns, with arbitrary fixed centers, converges in total variation to circle Haar whenever $kb^2\to\infty$, uniformly in those centers. Indeed the squared $L^2$ distance of the density from 1 is
$$
 2\sum_{j\ge1}|\operatorname{sinc}(\pi j b)|^{2k},
 \qquad \operatorname{sinc}(x)=\sin(x)/x .
$$
For $jb\le1$, continuity and the quadratic expansion at zero bound the summands by $\exp(-c_1 k b^2 j^2)$ for an absolute $c_1>0$. For $jb>1$ use $(\pi j b)^{-2k}$ and integral comparison, giving at most $\pi^{-2k}(1+1/(b(2k-1)))$ for the tail before doubling. Both parts vanish. Total variation is bounded by half the $L^2$ distance. Extra independent summands can only contract this distance to Haar.

Condition on everything before a fresh cutoff tick. Its physical output $V$ consists of fixed translates of independent $\mu_N$ variables. Consider $B^d DV$ at a fixed finite set of sites, each using a disjoint square of $M=4^d$ sites for the sum. The stencil of $D$ can still cross the boundaries. We claim convergence to product Haar whenever $M\epsilon_N\delta_N^2\to\infty$, uniformly in those translates.

* Use independent flags of probability $\epsilon_N$ to select the product-square component at each site. The other component can be arbitrary. With probability tending to one every block contains at least $M\epsilon_N/2$ flags, by binomial variance and a finite union bound. Conditional on the flags the second-angle sums converge to product Haar by the arc estimate, since $D$ keeps these angles.
* Now condition on all second angles needed by the stencils, the flags and the unflagged variables. First angles at the flagged sites remain independent uniforms on translated arcs. Each inverse circle map has angular derivative between $c=(1-3\alpha)/(1+3\alpha)$ and $1/c$, by the formula $(1-r^2)/|1-rz|^2$. Its image density on an arc of length at least $c\delta_N$ is at least $c/\delta_N$. It thus contains a uniform arc of width $c\delta_N$ with mixture weight $c^2$. Select these independently. With probability tending to one each good block has at least $c^2 M\epsilon_N/4$ selected arcs. The same estimate gives product Haar for the first sums, with an error uniform in the conditioning on good flags.

Replacing the conditional first sums by fresh Haar costs at most this error plus the probability of bad flags. The second sums then have the preceding marginal estimate. This proves the joint claim, without assuming independence across the boundaries after applying $D$.

## 4. From a tick to the selected process

Index cutoff noises by the **output** tick $j$ they create, so noise $\xi_{j-1}$ has label $j$. Let $\mathcal F_j$ contain the noises through that label. At level $n$ put $d=N-n$. For $m\ge2$ the last accessible label is
$$
 J=2+(m-2)2^d,\qquad
 DU_{n,m}=B^d DU_{N,J}+G_{n,m},\qquad G_{n,m}\ \text{is }\mathcal F_{J-1}\text{-measurable}.
 \tag{5}
$$
For $d=0$ the remainder is zero. Otherwise $DU_{n,m}=SU_{n,m-1}+BDU_{n+1,2m-2}$. The child has the same $J$. The self term uses an earlier label, or is deterministic at local time one for $n<N$. This proves (5) by induction in depth and, at the same depth, in time. Earlier outputs are measurable by their corresponding labels.

For a fixed level, finitely many sites and successive $m=2,\ldots,h$, the conditional estimate of Section 3 applies at every $J$ in (5), since $G$ is already known. Replacing these conditional laws by independent Haar costs at most the sum of their errors by telescoping. In particular the finite projected row history of $DU$ from local time two converges to independent Haar. For arbitrary finite observations choose the largest observed level $n$. At $N>n$ its times zero and one are deterministic. Its later rows after applying $C$ have the stated common limit. The coarser observations are deterministic images of finitely many of these variables and initial coordinates by (1). This proves process convergence, including all deterministic constraints, by contraction of total variation.

For clarity, at physical time one the labels for successive positive levels are $2+(1-2^{1-n})2^N$, strictly increasing with $n$. The same conditional replacement therefore gives independent Haar latent rows across any fixed list of positive levels. Applying the finite stencils $C$ gives (3), with level zero deterministic. Uniformity and the finite input dependence of (3) on cylinder events also identify its iterates at integer times. No convergence in total variation of entire infinite products is needed.

## 5. Spatial signal and sharpness

Under $\nu$ condition on the second components. For an independent Haar $z$, the constant coefficient of $(z+r)/(1+rz)$ is $r$, by the uniformly convergent geometric series for $|r|\le3\alpha$. Thus $X_i=\mathrm{Re}(CU)_i^{(1)}$ for $U\sim H$ has conditional mean $r_i$, unconditional mean zero, and distinct first components are conditionally independent. Neighboring three-site stencils overlap in exactly one site, whose real part has variance $1/2$. Hence
$$
 \mathbb E_\nu[X_i X_{i+e_j}]-\mathbb E_\nu[X_i]\mathbb E_\nu[X_{i+e_j}]
 =\alpha^2/2,\qquad j=1,2 ,
$$
where $X$ here denotes the corresponding physical reading. This is a one-site measurement at each end. No correlated forcing or shared random input is prescribed.

For necessity in the stated mixture family take all initial angles zero. Both $C$ and $D$ fix zero. Every nonterminal level at local time one is zero. At local time two the second-angle output on level zero at the origin therefore equals the sum of the cutoff second angles at local time two over $I=\{0,\ldots,2^N-1\}^2$. Write $\xi_{j,i}=(x_{j,i},y_{j,i})$. This sum is exactly
$$
 \sum_{i\in I}(x_{0,i}+y_{0,i}+y_{0,i-e_1}+y_{0,i-e_2}+y_{1,i})\pmod1 .
$$
There are at most $5\cdot4^N$ independent site–tick vectors, each with coefficient pair $(p,q)$ bounded by 3 in each coordinate. Its first-character factor is
$1-\epsilon_N+\epsilon_N\operatorname{sinc}(\pi p\delta_N)\operatorname{sinc}(\pi q\delta_N)$
with the continuous convention at zero. This is real and at least $1-C_0\epsilon_N\delta_N^2$ by the cosine bound. On a subsequence with bounded $4^N\epsilon_N\delta_N^2$ the product is bounded away from zero, contradicting the Haar second marginal. This also rules out selection in the weak topology there.

## 6. Context

[Mailybaev and Moriconi, Section 4 and closing discussion](https://arxiv.org/abs/2602.24221) give the scale–time kernel construction for a single site per level and discuss extension in space. [The related submission on PC-5491](https://github.com/OpenRSI-Foundation/physics-commons/issues/8839) treats temporal persistence in the cat cascade. The spatial stencil, conditional arc argument and sharp mixture threshold here concern a different construction. We claim a local model and an attracting class, without uniqueness among all fixed points, long-range order, or implications for a particular fluid equation.
