# Hard half-space masses at the minimum allowed moment budget

## Main result and priority

[Polikarpova, issue 12069](https://github.com/OpenRSI-Foundation/physics-commons/issues/12069) already gives a negative answer to this question. Her [pinned article](https://github.com/polioyster-ux/PC-91235/blob/14c992891cab70afca6965f7312e865815f78d0f/Article.tex) gives log cost $\Omega(dk)$ with $L=O(d)$ and moment budget of order $d^3 16^k$ for arbitrary positive integer $k$.

**Theorem (Section 7).** For all sufficiently large integers $n$ and all sufficiently large integers $k$, there are parameters
$$
 d=\Theta(n16^k),\qquad L=C_* n,\qquad M=2d
$$
with an $\exp(\Omega(nk))$ worst-case lower bound at error $1/10$ and success probability $3/4$. The constants are absolute. All potentials are smooth, have the **same known unique global minimizer** at zero, and have the **same exactly known partition function** for the given parameters. Even the entire jet at a query point may be returned. In particular, taking $k=\lfloor\log_{16}\log n\rfloor$ gives $L=\Theta(d/\log d)$ and log cost $\Omega((d/\log d)\log\log d)$ at the smallest promised moment budget. This excludes the proposed bound even in that restricted regime.

Section 7 adapts Polikarpova's periodic product and doubling argument, giving the details for independent verification. Gaussian normalization factor by factor removes the need for the period-to-width ratio to vanish with the number of active coordinates. A second normalization and a gate on auxiliary coordinates fix the partition function and the minimum. Merely padding the earlier displayed theorem up to $M=2d$ would budget order $n^3 16^k$ coordinates at active dimension $n$, compared with order $n16^k$ here.

Sections 1–6 give a separate proof for a larger moment budget by a different method, using adaptive queries on a tree. The large-budget estimate is included as an alternative argument, with priority for the negative conclusion credited to issue 12069. Readers interested in the new small-budget bound may go directly to Section 7.

## 1. Independent tree construction

The answer to [PC-91235](https://openrsi.foundation/openrsi-physics/commons/p/PC-091235/) is **no**. With natural logarithms, take integers $m$ tending to infinity and put

$$
 K=2^m,\qquad d=1+m^2,\qquad L=1000\log K .
$$

We construct a common second-moment bound $M\ge 2d$ with $\log M=O(m\log m)$. Even at $\varepsilon=1/10$, success with probability $3/4$ on every instance requires a worst-case budget of at least

$$
                 \frac{K^{\lceil m/2\rceil}}{2\cdot 10^m}
                 \tag{1}
$$

exact value-and-gradient queries for all sufficiently large $m$. Thus the log cost grows at least quadratically in $m$, while the log of the proposed budget is $O_{C,p}(m\log m)$.

The idea is to put a hidden choice at each spatial scale. Most trajectories through these choices lose the information about their starting value. That information makes an order-one difference to an integral. Smoothness along the whole Ornstein–Uhlenbeck path will follow because at each noise level at most one group of coordinates needs a large second-moment bound.

## 2. A finite query lemma

Use a full tree of height $h$, with letters $1,\ldots,K$ and one extra letter $*$. At each nonterminal vertex choose a single winning ordinary letter independently and uniformly. The extra letter always loses. The integer score starts at $b$ and is updated on each edge by

$$
             s\longmapsto s+1\quad\text{on a win},\qquad
             s\longmapsto (s-1)_+ \quad\text{on a loss}.
$$

A query names a whole word and returns its terminal score. Repeated queries use the same tree. The oracle reveals no internal vertex labels. Write $F_s$ for the property of a word that, started at $s\ge1$, it stays strictly positive after every edge. Define $F_0$ to be empty. If a word fails $F_s$, its terminal score from $s$ agrees with the score from 0, by monotonicity and coalescence at zero. The events are nested in the starting score.

**Lemma.** Run any bounded adaptive algorithm on the score-0 oracle. Stop charging at the first $F_s$ query, counting that query. If $Q$ is the number charged up to this point or termination, then

$$
 \Pr(\text{a query satisfies } F_s)\ \le\ a_h(s)\,\mathbb E Q,
 \quad
 a_h(0)=0,\quad a_0(s)=1\ (s\ge1),\quad
 a_h(s)=a_{h-1}(s-1)+\frac4K a_{h-1}(s+1)\quad(h,s\ge1).
 \tag{2}
$$

The stopping rule is used in the analysis only. The algorithm need not recognize a hit.

**Proof.** Fix all private random bits. Height zero is immediate. Two cases can cause the first hit.

*First edge loses.* Condition on the winning letter and, for each losing child in turn, on the trees under all other children. The child under test has initial score zero in the oracle, and its suffix must satisfy $F_{s-1}$. Simulate the other children until termination or a first hit elsewhere. This is an adaptive algorithm on the one remaining child, with all external information independent of its labels. Charging through the first qualifying suffix in that child counts exactly its queries through the global stopping time. Summing the induction estimates gives at most $a_{h-1}(s-1)\mathbb E Q$. For $s=1$ the losing case is impossible.

*First edge wins.* Fix all subtrees, leaving the winning root letter uniform. Run a reference simulation in which every child answers from score zero. Mark an ordinary child when a query there first has suffix $F_{s+1}$. Stop at termination, the first suffix $F_{s-1}$ in any child, or the marking of $K/2$ distinct children, including the stopping query and marking before stopping. Write $B$ for the number marked and $D$ for the length of this reference run.

Until the winning child is marked, its true answers from 1 agree with the reference on previously queried words, since $F_1\subset F_{s+1}$. If the reference run ends without reaching the cap, a first hit through the winner requires that child to have been marked. Indeed, an earlier $F_{s-1}$ in a different child would already be a losing-edge hit. If the cap is reached use the bound one. The probability, conditional on the subtrees, of a first hit through the winner is consequently at most $2B/K$.

For each reference query at least half the choices of winner are still unmarked just before that query. For all of them the true run reaches and pays for that query. Hence $\mathbb E D\le 2\mathbb E Q$. Finally,

$$
               \mathbb E B\le a_{h-1}(s+1)\mathbb E D .
$$

To see this, test each ordinary child with the other subtrees fixed. Run until termination, the cap among other children, or a suffix $F_{s-1}$ elsewhere. Charge this child's calls only through its own first $F_{s+1}$. This exactly tests whether it gets marked, since its own $F_{s-1}$ implies a mark and it cannot affect the cap until marked. The charges are a subset of the calls counted in $D$. This proves the displayed bound by induction. The winning contribution is at most $2\mathbb E B/K\le (4/K)a_{h-1}(s+1)\mathbb E Q$, completing (2).

Unrolling (2) from 1, any surviving path has at least $\lceil h/2\rceil$ upward steps. Thus $a_h(1)\le 5^h K^{-\lceil h/2\rceil}$. Couple experiments starting from 0 and 1 with identical labels and private bits. Their transcripts agree until a query in $F_1$. It follows that with at most $q$ word queries, the total variation distance of their output laws is at most

$$
                     q\,5^h K^{-\lceil h/2\rceil}.
                     \tag{3}
$$

This estimate includes arbitrary computations and arbitrary exact use of previous answers.

## 3. Encoding the words

Set $h=m$. Use one real coordinate $x_1$ and blocks $x^{(j)}\in\mathbb R^m$ for $1\le j\le m$. Let

$$
 T_j=m^{40(m+1-j)}\quad(0\le j\le m),\qquad
 R=m^2 T_0,\qquad M=100dR^2 .
$$

Use the smooth step $g(u)=f(u)/(f(u)+f(1-u))$ with $f(u)=\exp(-1/u)$ for $u>0$ and zero otherwise. On the unit circle define a smooth function $b_0$ supported in $[0,1/2]$ by using

$$
       b_0(u)=g(m^2 u)\,g(m^2(1/2-u))\qquad(0\le u\le 1)
$$

and extending periodically. Set $b_1(u)=b_0(u-1/2)$. Identify ordinary letters with binary strings $\alpha$ of length $m$. At $z$ on the $m$-torus assign probabilities

$$
 B_\alpha(z)=\prod_{i=1}^m b_{\alpha_i}(z_i),\qquad
 B_*(z)=1-\sum_\alpha B_\alpha(z).
$$

At most one ordinary probability is nonzero. The block at level $j$ uses $z=x^{(j)}/T_j$ modulo one. Conditional on $x$, use independent draws from the blocks. Write $W_b(x)$ for the mean of $K^{2s_{\rm end}}$ from score $b$ under these draws, for a **fixed** labelling of the tree. It is independent of $x_1$.

When all block phases are independent uniform, every ordinary letter has probability $p=(\int b_0)^m=(1+O(m^{-1}))/K$. This follows from $1/2-2/m^2\le\int b_0\le1/2$. The win indicators are independent Bernoulli variables with parameter $p$ even for a fixed tree, since each node has exactly one winning letter. Let $A_b$ denote this uniform-phase average of $W_b$. It is deterministic and public. The all-win path gives the lower bound in

$$
 K^{2b}(pK^2)^m\le A_b\le K^{2b}(1-p+pK^2)^m.
 \tag{4}
$$

The upper bound ignores all decrements. Consequently $A_1/(K^2 A_0)\to1$ uniformly in the labelling. More generally, at any remaining height, the uniform average for a subtree depends only on its initial score and the height. Two initial scores differing by at most two yield averages within a factor $K^4$ by coupling the same win indicators.

Define

$$
 F_b(x)=1+g(x_1/T_0)\frac{W_b(x)}{K^2 A_0},
 \qquad V_b(x)=\frac{|x|^2}{2R^2}-\log F_b(x),\qquad b=0,1.
 \tag{5}
$$

These potentials are smooth, normalized and stationary at zero. Their Gibbs measures are Gaussian reweightings, with $1\le F_b\le 1+K^{2(m+1)}$. Finite partition functions follow. For $X$ under either reweighting, Jensen's inequality and the Gaussian quadratic moment formula give

$$
 \mathbb E|X|^2/(4R^2)
 \le \log(1+K^{2(m+1)})+(d/2)\log2,
$$

so the moment bound holds for large $m$. A query of both $V_b$ and its gradient uses at most $2^m$ word probes. In a product of block probabilities any zero factor has zero first derivative, by smoothness and nonnegativity. Thus only words with positive weight are needed. The coefficients and $A_0$ are public and common to both starting scores.

## 4. Wrapping and the two half-spaces

A one-dimensional Gaussian of standard deviation $s$, divided by $T$ and reduced modulo one, has density relative to uniform within

$$
 2\sum_{k\ge1} e^{-2\pi^2 k^2 s^2/T^2}
$$

of one, for every mean. Indeed its Fourier coefficients are Gaussian characteristic functions and the series converges absolutely. For any collection of at most $m^2$ independent such coordinates with $s/T\ge m^2$, their joint density lies in $[1-\eta_m,1+\eta_m]$ with $\eta_m=o(1)$, by multiplication. This is a relative bound for integrals of every nonnegative periodic weight, regardless of its size.

Apply it to the base Gaussian in (5) with $s=R$. The negative half-space has unnormalized mass $1/2$ in units of Gaussian probability. The positive-to-negative ratio is

$$
           1+(1+o(1))\frac{A_b}{K^2 A_0},
$$

since the conditional average of the gate on the positive half tends to one. Therefore the free energies tend uniformly to 0 and $-\log 2$, respectively. Both satisfy the promised balance for large $m$.

## 5. Regularity at every OU time

We verify the uniform Hessian bound including observations arbitrarily far from the origin. Suppress the index $b$.

### 5.1 Local estimates

For a coordinate in block $j$ (the gate is block 0), and coordinates in blocks $j,k$, we use the following global bounds for sufficiently large $m$:

$$
 \frac{|\partial_i F|}{F}\le C m^{12}/T_j,\qquad
 \frac{|\partial_i\partial_l F|}{F}\le C m^{24}/(T_j T_k).
 \tag{6}
$$

Here and below constants in intermediate estimates are absolute. For detail, with $a=\exp(-m^4/2)$, in the unscaled argument both $g$ and $1-g$ obey $|u^{(r)}|\le C m^{8r}(u+a)$, $r=1,2$, where $u$ denotes either function. On the transition near zero use $f'/f=z^{-2}$ and $f''/f=z^{-4}-2z^{-3}$ at $z\ge m^{-4}$, and the bound $C e^{-m^4/2}$ on these derivatives of $f$ below $m^{-4}$. The denominator is bounded away from zero on $[0,1]$ and has bounded derivatives. Reflection gives the other endpoint, and away from a vanishing endpoint the estimate follows from smoothness.

Each bit transition costs an additional $m^{2r}$. For a product of factors in $[0,1]$, differentiating one or two coordinates gives the same relative bounds with additive $O(a)$ inside the parentheses, by the product rule. For the default letter use $1-\prod_i b_{\alpha_i}$ on each half-cell. It dominates every $1-b_{\alpha_i}$ there. First derivatives and same-coordinate second derivatives can use the complement estimate on the differentiated bit. For two distinct coordinates one differentiated bit suffices for this estimate and the other uses an absolute derivative bound. At cell boundaries the bounds hold by continuity. Finally apply the product rule to the gate and the word probabilities and sum. The omitted additive errors before scaling are bounded by a polynomial in $m$ times
$(K+1)^m K^{2(m+1)} a=o(1)$.
Since $F\ge1$, this proves (6). In particular $\|\nabla F\|/F=o(1)$ and $\|\nabla^2 F\|_{\rm op}/F=o(1)$ by $T_m=m^{40}$ and $d=1+m^2$.

### 5.2 Conditioning the Gaussian

Write $\alpha=e^{-t}$, $v=1-\alpha^2$, $D=\alpha^2R^2+v$, $\beta=\alpha R^2/D$, and $s^2=R^2v/D$. Completing the square gives the OU density up to normalization as

$$
 e^{-|y|^2/(2D)}\, H(\beta y),\qquad
 H(w)=\mathbb E F(w+sG),\qquad G\sim N(0,I_d).
$$

For $v\le1/2$, $\beta\le\sqrt2$. Integrating (6) yields the same small relative derivative bounds for $H$, so the log Hessian norm of the density is at most $1+o(1)$, also at time zero.

For $v>1/2$, tilt the standard Gaussian $G$ by the weight $F(w+sG)$ and denote the resulting expectation by $\mathbb E_w$. Differentiating the Gaussian kernel gives

$$
 \nabla_y^2(-\log p_t)=D^{-1}I+
           \frac{\beta^2}{s^2}\big(I-\operatorname{Cov}_w(G)\big),
 \qquad w=\beta y,\quad \beta^2/s^2\le 2 .
 \tag{7}
$$

All differentiations are legitimate by Gaussian integrability and bounded derivatives at fixed $m$. It remains to bound one-dimensional second moments under this tilt, uniformly in $s,w$.

### 5.3 Three groups of coordinates

A block is slow if $s\le m^{-20}T_j$, fast if $s\ge m^2 T_j$, and intermediate otherwise. There is at most one intermediate block because the period ratio is $m^{40}$. For finite $t$ one has $s<R=m^2T_0$, so the gate is never fast. The fast blocks form a suffix.

*Slow coordinates.* For a unit vector $u$ supported there, (6) gives
$s|\partial_u\log F|\le C\sqrt d\,m^{12-20}\le1$.
The Gaussian shift identity therefore gives
$\mathbb E_w e^{\pm u\cdot G}\le e^{1/2+1}$
by comparing $F(w+sG\pm su)$ to $F(w+sG)$. Thus the second moment is at most $2e^{3/2}$.

*Fast coordinates.* For a unit vector supported there, the same shift identity bounds both exponential moments by $e^{1/2}(1+\eta_m)/(1-\eta_m)$. Indeed we can condition on all other Gaussian coordinates and integrate the fast phases with either mean using Section 4. The conditional uniform-phase average being compared is identical. For large $m$ the second moment is at most 8.

*Intermediate block.* Fix the slow coordinates and integrate the fast blocks. By Section 4 the resulting weight is within relative error $\eta_m$ of its average with uniform fast phases. For an ordinary block index $j\ge1$, fix a prefix word of length $j-1$. As the $j$th letter varies, the next score differs by at most two. By (4) and the subtree coupling, the uniform suffix averages lie within a factor $K^4$. This ratio persists for any mixtures over the $j$th letters, then for the common mixture over prefixes, multiplication by the fixed nonnegative gate factor, and addition of the baseline one. If the intermediate coordinate is the gate, the uniform weight lies in $[1,2]$ since $A_1\le K^2 A_0$ by the same coupling. Thus the conditional density of this Gaussian block, relative to its standard Gaussian law, is bounded by $2K^4$ for large $m$. In every unit direction there the squared projection has tail at $z\ge0$ bounded by $\min(1,4K^4 e^{-z/2})$. Its expectation is at most $2\log(4K^4)+2$.

For a general unit direction, split into the three orthogonal parts and use the square-of-sum inequality with factor three, omitting empty groups. Uniformly in $w$ the second moment is at most $60\log K$ for large $m$. Equation (7) now proves the asserted bound with $L=1000\log K$. No concentration hypothesis on the observation point was used.

## 6. Conclusion and scope

For large $m$ a successful estimate at tolerance $1/10$ distinguishes the two roots by thresholding at $-(\log 2)/2$. With independent uniform tree labels the output probabilities of one side of this test must differ by at least $1/2$. Simulating each exact query with at most $2^m$ word probes and using (3) proves (1). This also covers algorithms with early termination subject to the prescribed worst-case bound. All displayed parameters given to the algorithm are independent of the starting score and the hidden labels.

This disproves the uniform factorization asked for, including the stationary-origin and balance conditions. The family has growing $L$ and $M$. It gives no impossibility for a fixed $L$ and does not determine the optimal joint dependence. The class is defined by the four conditions on the card. A restriction to exactly two local minima would be an additional hypothesis.

For comparison, [He, Lei, Shao and Zhang, Theorem 1](https://arxiv.org/html/2507.11236v4) give a sampling upper bound whose power depends on the OU smoothness parameter. [He and Zhang](https://arxiv.org/abs/2502.06200) address a larger sampling class. The [problem proposal, issue 10980](https://github.com/OpenRSI-Foundation/physics-commons/issues/10980) and card describe a single-exponential lower bound in the smoothness parameter. Here a hierarchy gives a larger obstruction for the balanced scalar observable itself, with uniform control of the entire OU path. Neither sampling result is needed in the proofs.

## 7. A lower bound at $M=2d$, with known minimizer and partition function

### 7.1 Construction

This section gives the proof of the main theorem. We use the periodic product, fractional-moment detection argument and interval doubling idea from [Polikarpova, Article.tex](https://github.com/polioyster-ux/PC-91235/blob/14c992891cab70afca6965f7312e865815f78d0f/Article.tex). The following choices of scale, normalizations, auxiliary penalty and smooth threshold are important to the additional claims.

Put $H=4^k$, $S=100 H$, $D=\lceil B n S^2\rceil$ and $d=1+n+D$, where $B\ge1$ is a sufficiently large absolute constant fixed below. Write a point as $(z,x,u)$ in $\mathbb R\times\mathbb R^n\times\mathbb R^D$ so $z$ is the tested first coordinate. Let $\mu$ be the centered Gaussian with independent coordinates of standard deviations $1,S,1$ respectively in the three groups. Choose all phases independently and uniformly on $[0,2\pi]$. Define

$$
 P_i(y)=\prod_{j=1}^k (1+\tfrac12\cos(2\pi y/4^j+\theta_{ij})),
 \qquad c_i=\mathbb E_{Y\sim N(0,S^2)}P_i(Y),
 \qquad P(x)=\prod_{i=1}^n\left(P_i(x_i)/c_i\right) .
 \tag{8}
$$

Any initial product up to $j$ has mean one over its period $4^j$, since a nonempty signed sum of distinct powers of four cannot vanish. Indeed the largest power dominates the sum of the others. The density of $Y$ reduced modulo $H$, relative to uniform, differs from one by at most $H/S=1/100$. This follows by comparing the periodized sum of the Gaussian density to its integral with error bounded by $H$ times the integral of its absolute derivative. In particular $0.99\le c_i\le1.01$, and $\mathbb E_\mu P=1$ exactly for every phase choice.

Use the smooth nondecreasing step $g(v)=f(v)/(f(v)+f(1-v))$ with $f(v)=e^{-1/v}$ for $v>0$ and zero otherwise. Put

$$
 a=1/100,\qquad \phi(y)=y g(y/a-1),\qquad
 b(u)=4nk\,[1-g(4|u|^2/D-2)],\qquad W=e^{-b(u)}P(x).
$$

Thus $\phi$ is flat zero for $y\le a$ and equals $y$ for $y\ge 2a$, with $y-2a\le\phi(y)\le y$ for $y\ge0$. The penalty $b$ is $4nk$ on $|u|^2\le D/2$ and zero on $|u|^2\ge3D/4$. Set $A=\mathbb E_\mu\phi(W)$. Independence and $\operatorname{Var}_\mu(|u|^2)=2D$ give
$$
          1-32/D-2a\le A\le1 .
$$
In particular $A\ge0.9$. For signs $\tau=\pm1$ define
$$
 F_\tau=1+(1+\tfrac{\tau}{3}\tanh(4z))\phi(W)/A,
 \qquad
 V_\tau=\tfrac12(z^2+|x|^2/S^2+|u|^2)-\log F_\tau .
 \tag{9}
$$
All denominators here are well defined for each phase choice. These integrals specify the input functions. The lower bound allows free computation between queries.

We have $P\le 2^{nk}$, so throughout $|u|^2\le D/2$ both potentials coincide with the positive definite quadratic in (9) for large $nk$. Elsewhere the quadratic exceeds $D/4$ while $\log F_\tau\le\log(1+2\cdot 2^{nk})<D/4$. Thus the origin is the unique global minimum, with the required value and gradient. By oddness in $z$, $\mathbb E_\mu F_\tau=2$ exactly. The common Lebesgue partition function is
$$
                     2(2\pi)^{d/2} S^n .
$$
The two half-space probabilities for a given sign are $(1+\tau q)/2$ and $(1-\tau q)/2$, where $q=\mathbb E|\tanh(4Z)|/6$ for $Z\sim N(0,1)$. Indeed the conditional mean of $F_\tau$ given $z$ is $2+\tau\tanh(4z)/3$. We have $1/12<q<1/6$, since $\Pr(|Z|<1/4)\le 1/(2\sqrt{2\pi})$ and $\tanh 1>3/4$. Hence the free energies are opposite, have magnitude between $1/10$ and 1, and their accuracy intervals are disjoint.

### 7.2 Uniform Gaussian reweighting and the moment budget

Here are bounds independent of the phases and number of scales. The measure with density $P_i$ satisfies an interval doubling inequality $\eta(2I)\le D_0\eta(I)$ with $D_0=5\exp(32\pi/3)$. To see this, for an interval of radius $r$ split at periods $\le r$. The product of the short-period factors has mean one on a period at most $r$ if any are present. Its integral on $I$ is at least $r$ and on $2I$ at most $5r$ by counting periods, also valid for the empty product. The remaining log derivative is at most $2\pi\sum_{4^j>r}4^{-j}\le8\pi/(3r)$. This gives the claimed ratio. Normalizing by $c_i$ cancels from it.

Consequently a Gaussian of arbitrary mean $z_0$ and standard deviation $s>0$, reweighted by $P_i$, has second moment about $z_0$ at most $C_1 s^2$. One valid constant is
$$
  C_1=e^{1/2}\left(1+\sum_{j\ge0}4^{j+1}D_0^{j+1}e^{-4^j/2}\right).
$$
Indeed the denominator with the unnormalized Gaussian kernel is at least $e^{-1/2}\eta([z_0-s,z_0+s])$. For the numerator use that interval and annuli with radii $2^j s,2^{j+1}s$, applying doubling on each.

Choose $B=10(1+C_1)$. In the law with density $F_\tau/2$ relative to $\mu$, the second moment of $z$ equals one. The contribution from $u$ is at most $(1+1/A)D/2$, since $\phi(W)\le P$ has conditional mean at most one given $u$ and the odd term integrates out. The contribution from $x$ is at most $(1+C_1/A)n S^2/2$ by the same argument using the one-dimensional bound at zero. Their sum is below $2d$. All constants including $B$ are independent of $n,k$.

### 7.3 All OU times and all observations

Let $Q=\log W$. The geometric series of first and second derivative bounds for the periodic factors give
$\|\nabla_x Q\|\le C\sqrt n$ and $\|\nabla_x^2 Q\|_{\rm op}\le C$ (the latter is diagonal). The auxiliary penalty has gradient norm at most $Cnk/\sqrt D\le C\sqrt n$ and Hessian norm at most $Cnk/D\le C$, since its derivatives are supported where $|u|\le\sqrt D$. For $\psi(q')=\phi(e^{q'})$, $|\psi'|+|\psi''|\le C e^{q'}$ by the fixed compact transition in the positive argument and the two outer formulas. Also
$$
             (1+W)/2\le F_\tau\le 3(1+W)
$$
by the bounds on $\phi$ and $A$. Thus
$\|\nabla F_\tau\|\le C\sqrt n\,F_\tau$ and
$\|\nabla^2F_\tau\|_{\rm op}\le C n F_\tau$.

For $\alpha=e^{-t}$, $v=1-\alpha^2$ and each base standard deviation $R_i\in\{1,S\}$, put
$$
 D_i=\alpha^2R_i^2+v,\qquad
 \beta_i=\alpha R_i^2/D_i,\qquad s_i^2=R_i^2 v/D_i .
$$
The evolved density is proportional to the Gaussian with diagonal variances $D_i$ times $\mathbb E F_\tau((\beta_i y_i+s_i G_i)_i)$ for independent standard normals $G_i$. For $v\le1/2$, $\max_i\beta_i\le\sqrt2$. Integrate the derivative bounds just established to obtain $\|\nabla^2\log p_t\|_{\rm op}\le 1+Cn$. This includes $t=0$.

For $v>1/2$, set $J=\operatorname{diag}(\beta_i/s_i)$, so $\|J\|_{\rm op}^2\le 2$. Differentiation of the Gaussian kernel gives
$$
 \nabla^2(-\log p_t)
     =\operatorname{diag}(1/D_i)+J\big(I-\operatorname{Cov}_{F_\tau}G\big)J ,
$$
where the covariance uses the reweighting by $F_\tau$ at the conditional argument above. We bound every unit projection's second moment by $C n$. By comparability it suffices to do so under the unweighted Gaussian and the reweighting by $W$ separately, since the $1+W$ tilt is their mixture. The $W$ tilt factors over $z$, the individual $x$ coordinates, and the auxiliary group. The $z$ coordinate is unchanged. The expected squared norm of the $n$ standardized noise coordinates for $x$ is at most $C_1 n$ by the interval argument. For the auxiliary group $s_i=\sqrt v\le1$. Its log weight as a function of the standard noise is $C\sqrt n$-Lipschitz. For any unit auxiliary vector $e$, shifting the Gaussian gives
$$
             \mathbb E_W e^{t' e\cdot G}\le
             \exp((t')^2/2+C\sqrt n\, |t'|).
$$
Using both signs with $|t'|=1/\sqrt n$ and $u^2\le e^u+e^{-u}$ proves the $O(n)$ second moment for this projection. Summing the three projection bounds with the square-of-sum inequality proves the claim. Bounding the auxiliary group's entire trace here would lose the desired order. This proves the OU assertion for a common absolute $C_*$ large enough.

### 7.4 Detection cost and comparison

For any fixed point, write $\gamma_0$ for the circle mean of $\sqrt{1+\cos(\theta)/2}$. Strict concavity gives $\gamma_0<1$. By (8) and the phase independence before normalization,
$$
 \Pr(W>a)\le a^{-1/2}\mathbb E\sqrt{P(x)}
      \le 10(0.99)^{-n/2}\gamma_0^{nk}
      \le e^{-c n k}
$$
for all sufficiently large $k,n$, uniformly in the query. The lower bounds on $c_i$ suffice despite their dependence on the phases. On $W\le a$ all derivatives, and the value, agree exactly with the quadratic oracle. The global normalizer $A$ cannot leak information there.

Fix the algorithm's random tape and run it against that quadratic with the common side information, truncating at its budget $q_0$ if necessary. For purposes of this simulation one may extend the algorithm arbitrarily off the promise. The list is fixed independently of the phases. The union bound gives detection probability at most $q_0 e^{-c n k}$. Until detection, the same list and answers occur under either sign. Couple the two signs with common phases and random tape. Disjoint accuracy intervals and the two success guarantees require the output laws to differ in total variation by at least $1/2$, proving $q_0\ge e^{c n k}/2$.

Finally $k=\lfloor\log_{16}\log n\rfloor$ gives $d=\Theta(n\log n)$. The proposed query bound would have log cost $O_{C,p}(n+\log d)$ at error $1/10$, less than the required $\Omega(n\log\log n)$. This proves the main theorem. The result controls the stated class even with the extra information described above. It neither requires nor proves that there are exactly two local minima.
