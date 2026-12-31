# Three random balanced measurements have a computable limiting threshold

## 1. Answer and finite specification of the number

For [PC-91626](https://github.com/OpenRSI-Foundation/physics-commons/issues/15711) the answer is **yes**. Here is one exact value in the form of a converging sequence of real algebraic numbers with an explicit error bound. It only uses real matrices on words in three letters. We also obtain the elementary enclosure
$$
0.585164 < \tau_* \le \sqrt{3/8}.
$$
The lower endpoint improves the proposal's $0.584852\ldots$. The enclosure is a useful supplement to the arbitrary-precision specification below.

Let $G$ consist of words on $1,2,3$ with adjacent equal letters canceled. Denote the empty word by $e$, the letters by $a_i$, and reversal by $g^{-1}$. Write $\pi(g)\in\mathbb F_2^3$ for the three multiplicities modulo two, and $B_n$ for words of length at most $n$.

For each $n\ge1$ form the following explicit finite maximum $u_n$. Maximize $t\in[0,1]$ over real numbers $c_g=c_{g^{-1}}$ for $g\in B_{2n}$ with
$$
K=[c_{x^{-1}y}]_{x,y\in B_n}\succeq0,\qquad
c_g=\begin{cases}
{\bf1}_{g=e} & \pi(g)=0,\\
t\,{\bf1}_{g=a_i} & \pi(g)=e_i .
\end{cases} \tag{1}
$$
The other four parity classes are free. The matrix has order $3\cdot2^n-2$. It is feasible at $t=0$ by taking the identity kernel. Every variable occurs in the matrix by splitting the word at its midpoint and so has modulus at most 1. In particular the maximum exists, and $u_n$ decreases weakly by restriction.

For integers $j\ge6$ put
$$
k=2^j,\quad n=k^2,\quad r=1-\frac{6j}{k},\qquad
\eta=3r^{k+1}\left(\frac{k+2}{1-r}+\frac r{(1-r)^2}\right),
\quad
\delta=(8+\eta)(n+1)^{2/k}-8 .
$$
Then our value and certificate are
$$
\boxed{\displaystyle
\tau_*=\lim_{j\to\infty}u_{2\cdot4^j},\qquad
\frac{r\,u_{2\cdot4^j}}{1+\delta}\le\tau_*\le u_{2\cdot4^j}.} \tag{2}
$$
In particular the error of the upper approximation is at most $1-r/(1+\delta)=O(j2^{-j})$, since $r^k\le \exp(-6j)$ and $\eta=O(k^2\exp(-6j))$. For a prescription involving only finite integer tests, set $M=|B_{2n}|$ and $Q=kM$. Let $v_j$ be the maximum in (1) at radius $2n$ restricted to variables in $\{-Q,\ldots,Q\}/Q$ including $t$. Test positive semidefiniteness by the principal minors of the integer matrix $QK$. Then
$$
v_j\le u_{2n}\le v_j+1/k+1/(2Q).
$$
Indeed replace an optimizer by $(1-1/k)K+I/k$ and round each distinct variable to the nearest grid point, rounding all occurrences consistently and leaving the diagonal and prescribed zeros intact. The norm error is at most $M/(2Q)$ by the row sums, below the spectral margin $1/k$.

In particular the answer can also be written as the absolutely convergent rational series
$$
\tau_*=v_6+\sum_{j=6}^\infty(v_{j+1}-v_j).
$$
The error after reaching $v_j$ is at most $1-r/(1+\delta)+1/k+1/(2Q)$ by (2). These bounds are summable, proving absolute convergence by the triangle inequality. This gives a stopping test at any absolute tolerance. The finite problems are extremely large. No efficiency or elementary closed form is asserted.

The proof below shows almost sure convergence on a product sampling space, hence the requested convergence in probability. It uses fixed-word convergence to give upper bounds and constructs finite-degree parents for the other direction.

## 2. Random matrices give feasible kernels

Write $\mathrm{tr}_d$ for normalized trace and $A_g$ for the product in word order. Write $\lambda$ for the left regular representation of $G$, the free product of three groups of order two. Almost surely the tuple $A$ converges in traces and norms of fixed polynomials to $\lambda(a_i)$.

Indeed, by [Collins and Male, Theorem 1.4](https://arxiv.org/abs/1105.4345), the independent Haar unitaries together with the common balanced diagonal converge strongly. The latter has precisely the symmetric two-point law and both spectral points at every even size. One may extend the diagonal to odd sizes with multiplicities differing by one. In the free limit a nonempty reduced word in the conjugates of the centered diagonal involution has trace zero. Between successive diagonal factors the adjacent unitaries combine to centered products $u_i^*u_l$ with $i\ne l$, and the two outer unitary factors are centered too. Freeness gives the assertion. These are the regular moments, and faithful traces determine polynomial norms by moments of powers of $P^*P$. A single probability-one event suffices by countability and continuity in finitely many coefficients.

Take an optimal finite parent $(G_s)$, which exists by compactness. With $\chi_s(g)=\prod_i s_i^{\pi_i(g)}$, define
$$
c_g^{(d)}=\operatorname{Re}\sum_s\chi_s(g)\,\mathrm{tr}_d(G_s A_g).
$$
Each resulting word matrix is positive. Before taking real parts it is a sum of Gram matrices of $\chi_s(x)A_xG_s^{1/2}$ in normalized Hilbert–Schmidt space. The diagonal is 1. At parity zero the coefficient is $\operatorname{Re}\mathrm{tr}_d(A_g)$. At parity $e_i$ it is $\tau_d\operatorname{Re}\mathrm{tr}_d(A_i A_g)$. Along a subsequence realizing the limsup, pass at fixed $n$ to a convergent subsequence of the finitely many coefficients. The two types of prescribed coefficients have exactly the limits (1). Thus
$$
\limsup_d\tau_d\le u_n\quad\text{for every }n. \tag{3}
$$

## 3. A length estimate and the damped compression

Use the right convolution representation $\rho(g)\delta_y=\delta_{yg^{-1}}$, unitarily equivalent to $\lambda$ by inversion. Its matrix for coefficients $b$ has entries $b_{x^{-1}y}$. We use
$$
\left\|\sum_{|g|=l} b_g\rho(g)\right\|\le (l+1)\|b\|_2,\qquad
\left\|\sum_{|g|\le n} b_g\rho(g)\right\|\le (n+1)^2\|b\|_2 . \tag{4}
$$
For completeness, work on the left. In convolution on an input supported at length $h$, fix exactly $a$ canceled letters, $0\le a\le\min(l,h)$. A reduced output $uv$ splits uniquely into lengths $l-a,h-a$. Its coefficient is a sum of $b_{uw}\xi_{w^{-1}v}$ over words $w$ of length $a$ with both concatenations reduced. Cauchy–Schwarz in $w$ followed by summing over $u,v$ bounds the squared norm by $\|b\|_2^2\|\xi\|_2^2$, since each input has a unique split. For fixed $a$ the output lengths $l+h-2a$ are distinct as $h$ varies. Sum the $l+1$ operator estimates and then sum over lengths to obtain (4).

Take an optimizer of (1) at radius $2n$ with $n=k^2$. Each parity class indexes an identity principal block of $K$. In a Gram representation these eight sets consist individually of orthonormal vectors, so $0\preceq K\preceq 8I$ by Cauchy–Schwarz across classes. In particular
$$
\sum_{g\in B_{2n}}|c_g|^2=(K^2)_{ee}\le8.
$$
The kernel $r^{|x^{-1}y|}$ is positive with unit diagonal. Give each tree edge two unit vectors of inner product $r$, choose according to the side of the edge, and tensor over the finitely many edges in the ball. Entrywise multiplication therefore preserves both bounds on $K$.

Set $R=\sum_{g\in B_k}r^{|g|}c_g\rho(g)$. Its compression to $\ell^2(B_n)$ differs from the damped matrix only at lengths $k+1$ through $2n$.
Here the damped matrix is restricted to $B_n$ as well. The larger optimization radius $2n$ ensures that its root column before damping contains every coefficient needed in this difference. By (4), the norm of that difference is at most
$$
\sqrt8\sum_{l=k+1}^{2n}(l+1)r^l\le \eta.
$$
In particular the compression of $8I-R$ has norm at most $8+\eta$.

## 4. From the compression to an actual parent

Put $D=8I-R$. Since each factor increases support radius by at most $k$, all intermediate vectors through $D^k\delta_e$ stay inside $B_n$. Powers of the compression give the very same vectors. The coefficient vector of $D^k$ is, up to inversion, $D^k\delta_e$. Therefore
$$
\|D\|^k=\|D^k\|\le(n+1)^2\|D^k\delta_e\|_2
\le(n+1)^2(8+\eta)^k
$$
by self-adjointness and (4). Consequently $R\succeq-\delta I$ on the entire group.

Sign changes of the generators are implemented by the diagonal unitaries $\chi_s$ in the regular representation. Thus each signed polynomial $R_s$ has the same lower bound. For any fixed $\epsilon>0$ and all sufficiently large even $d$, simultaneously for the eight signs,
$$
R_s(A)=\sum_{g\in B_k}c_g r^{|g|}\chi_s(g)A_g
\succeq-(\delta+\epsilon)I .
$$
Indeed use norm convergence for $8I-R_s$. The polynomial coefficients and the radius are fixed while taking this limit. Define
$$
G_s=\frac{R_s(A)+(\delta+\epsilon)I}{8(1+\delta+\epsilon)} .
$$
Orthogonality of the eight characters and the exact parity constraints in (1) give $\sum_s R_s(A)=8I$ and $\sum_s s_iR_s(A)=8r u_{2n}A_i$ identically in finite dimension. This is a positive parent with visibility $r u_{2n}/(1+\delta+\epsilon)$. Letting $\epsilon$ decrease to zero gives the lower side of (2) for the liminf. Equations (2) and (3) now squeeze the two limits together as $j$ increases. This completes the convergence and value proof.

## 5. A smaller elementary interval

This section is independent of the approximation algorithm. We refine the variance calculation of [Xiaotian Li, proposal 15711](https://github.com/OpenRSI-Foundation/physics-commons/issues/15711). The upper bound $\sqrt{3/8}$ is from that proposal. Briefly, a parent implies
$t\|\sum_i\sigma_i\otimes A_i\|\le\sqrt3$ for the three Pauli matrices, by bounding each signed Pauli sum between $\pm\sqrt3 I$. The even normalized trace moments converge to the return counts of the 3-regular tree, since adjacent backtracks cancel their two identical Pauli factors. The limiting root moment norms tend to $\sqrt8$ by faithfulness and the tree adjacency norm. This proves the upper bound. The tree norm also follows by weighting each vertex by $2^{-\mathrm{distance}/2}$ in the Schur test and truncating the same weights to growing balls for the matching Rayleigh quotients.

Work with the limiting involutions in the left regular representation. Write $S_s=\sum_i s_i\lambda(a_i)$, $T_s=S_s^2$, and $E$ for uniform sign averaging. We have $0\preceq T_s\preceq8I$. In finite dimension $M_d=E|S_s(A)|$ gives a parent
$$
G_s=\tfrac18\big(I-tM_d+t(|S_s(A)|+S_s(A))\big)
$$
whenever $tM_d\preceq I$. Sign reversal kills the first moments of the even term. Uniform polynomial approximation of the absolute value on $[-3,3]$ and strong convergence give $\|M_d\|\to\|E\sqrt{T_s}\|$.

Set $b=27/10$, $d_0=3-b$, $R_0=\sqrt8$, $B=2\sqrt b(R_0+\sqrt b)^2$. For $0\le x\le8$,
$$
\sqrt x \le \sqrt b+\frac{x-b}{2\sqrt b}
-\frac{(x-b)^2}{B}\left(1+\frac{8-x}{40}\right).
\tag{5}
$$
Indeed the exact gap from the tangent is $(x-b)^2/[2\sqrt b(\sqrt x+\sqrt b)^2]$. The derivative of $(\sqrt x+\sqrt b)^{-2}$ is negative with magnitude at least $1/[R_0(R_0+\sqrt b)^3]$ in the interior, and $R_0(R_0+\sqrt b)<40$.

Let $W,L$ be the sums of $\lambda(g)$ over reduced parity-zero words of lengths four and six respectively. Counting cancellations in powers gives
$$
ET_s=3I,\quad ET_s^2=15I+W,\quad ET_s^3=87I+11W+L.
$$
For example before selecting parity the coefficient at distance $l>0$ in the next power is the preceding coefficient at $l-1$ plus twice that at $l+1$. At zero it is three times the preceding coefficient at 1. Thus
$$
E(T_s-bI)^2=(6+d_0^2)I+W,
$$
$$
E(8I-T_s)(T_s-bI)^2=(24-12d_0+5d_0^2)I+(3-2d_0)W-L .
$$
Writing $c=(43-2d_0)/4=53/5$, the combined bound in (5) needs just
$$
L-4cW\preceq\left(6+8c\sqrt5+\tfrac{12}7\right) I .\tag{6}
$$

### A free product estimate for (6)

A parity-zero word is a based loop on the three-cube starting at $000$, with the letters giving the toggled coordinates. Canceling backtracks identifies this subgroup with the fundamental group of the cube graph. The graph with $111$ omitted has a spanning tree consisting of the three edges from the origin and one incoming edge to each weight-two vertex. Each of the remaining three edges gives one of the square generators around the origin. Thus their orientations and inverses are exactly the six terms in $W$.

There are 30 reduced loops of length six (the recurrence above or direct enumeration). Six avoid $111$, contributing an operator of norm at most 6. The other 24 visit $111$ at step three. They are precisely $p_i p_j^{-1}$ from ordered pairs of three-step paths to $111$ with different last letters. Indeed, each of the three possible last edges has two such paths, and different final edges prevent cancellation.

Split these 24 into four sets of six. Label the two paths in each of the three classes by 0 and 1. For every even-parity binary triple, select one path from each class and take all six ordered differences. Each pair from different classes occurs once since its two labels fix the third. Let $D_0$ be the sum for one such triangle of paths $p_1,p_2,p_3$.

The based loop group is a free product of the free group on the three squares and the free group on $p_2p_1^{-1},p_3p_1^{-1}$. To see this, choose the three incoming tree edges at weight two precisely along the selected paths, and connect $111$ by the last edge of $p_1$. The two remaining edges at $111$ give those two generators. Collapsing the spanning tree gives the asserted free basis. The six terms of $D_0$ are distinct nonidentity elements of the second factor. We can estimate within the subgroup since its left action on the full group splits over right cosets.

In reduced free product form assign a word weight $5^{-m/2}14^{-l}$, with $m$ the total square-letter length in the first factor and $l$ the number of nonempty **syllables** in the second factor, regardless of their length. For the absolute kernel $cW+D_0$ the weighted row sum divided by the weight is at most
$$
2c\sqrt5+6/14 .
$$
Indeed a first-factor leading syllable has one shortening and five lengthening square moves. All six second-factor moves then add a syllable. At the identity the square contribution is smaller. At a second-factor leading syllable, the square moves contribute $6c/\sqrt5$. At most one of the six other moves removes the entire syllable and all the others preserve its count. The total is at most $6c/\sqrt5+14+5\le 2c\sqrt5+6/14$. By the symmetric Schur test this also bounds $\|D_0-cW\|$ (one can apply weighted Cauchy–Schwarz to finitely supported vectors). Adding the four estimates and the six omitted words gives (6).

Inserting (6) into (5) proves
$$
\|E\sqrt{T_s}\|\le
M_0=\sqrt b+\frac{d_0}{2\sqrt b}
-\frac{40(6+d_0^2)+24-12d_0+5d_0^2-6-8c\sqrt5-12/7}{40B}.
$$
Thus $\tau_*\ge 1/M_0>0.585164$. The [rational check](check.py) verifies the rounding, word counts and path decomposition.

## Scope and sources

[Bluhm, Lancien and Nechita](https://arxiv.org/abs/2507.20600), Conjecture 7.1, suggested $1/\sqrt g$ for random balanced measurements. The strict separation at $g=3$ was already present in the PC proposal. [Designolle](https://arxiv.org/abs/2509.10381) studies universal parents and extremal incompatibility. Here the new assertions are convergence for the specified triple, an effective two-sided determination of its typical limit, and an improved elementary lower bound. The approximation error in (2) concerns a deterministic word calculation. It gives no quantitative rate in the random dimension $d$.
