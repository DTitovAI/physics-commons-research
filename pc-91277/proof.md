# The sharp fifth-order cost of a dipolar echo by finite real-algebraic enclosures

## 1. Result

Use the three controls, positive times, universal spin networks and interval count of [PC-91277](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91277). Let $z_5(N)$ be the infimal time along $Z$ for matching $\exp(-tZ/2)$ through degree five with at most $N$ intervals. All times below are coefficients of $t$.

**Theorem.** The limit $L=\lim_{N\to\infty} N^{2/3}z_5(N)$ exists. The following gives its value in the convergent-enclosure sense requested in the question. Compute the single positive integer $K$ by §3. For rational $0<e\le 1/100$ let $P_e$ be the minimum of the finite polynomial programs in §4. Then
$$
 \boxed{\quad P_e/2\ \le L\ \le P_e/2+(3K/2)(100e)^{1/5}.\quad}       \tag{1}
$$
Thus one may, for example, take $L=\frac12\lim_{j\to\infty}P_{2^{-j}}$ starting at $j=7$. Both bounds are computable real algebraic numbers at each stage. There is no occurrence of $N$, the optimum of the original control problem, or an unknown convergence threshold in the programs. Their sizes can be very large. Section 8 also gives $L<1.688$ without computing a large program.

We use the path representation and four-spin test of [Zhang and Cui, §§2–3](https://github.com/DelicateNorman/dipolar-echo-overhead/blob/37968a0b8d591e712e735bb4a5c83ad0262bd55d/proof.md). The new reduction separates a diffuse second moment from finitely many large excursions and corrects **all** remaining coefficients exactly. The order of the error in (1) refers to the resolution of the programs, not to a speed of convergence in $N$.

## 2. Fourteen polynomial coordinates

Use letters $A=(X+Y)/2$, $B_1=(X-Y)/2$. The target is $A$. Parametrize a path by the absolute variation of its first coordinate. Its three velocities in coordinates $(x,v)$ are
$$
 X:(1,1),\quad Y:(1,-1),\quad Z:(-1,0).
$$
A backward segment of length $d$ therefore costs $d/2$ in physical $Z$ time. Start at zero, and track $w=\int v\,dx$ from the start. Let $T=N^{2/3}$ and multiply **all** lengths of the original path by $T$. Now its desired endpoint is $(T,0)$, backward length is $b=2Tz$, and total length is $T+2b$. Put $y=x/T$. All integrals below, including those on backward segments, are signed.

The exact test is endpoint $(T,0,0)$ in $(x,v,w)$ and vanishing of the following eleven integrals:
$$
\begin{array}{c|c}
 \text{integrand against }dx & \text{powers }j\\ \hline
 y^j w &0,1,2\\
 y^j v^2 &0,1,2\\
 y^j v^3 &0,1\\
 v^4,\ w^2,\ wv^2 &\text{each once}.
\end{array}                                                     \tag{2}
$$
We call the last eight entries the high tests. For **local** coordinates of a path use the same list with $x$ in place of $y$, starting at $(0,0,0)$. Dilation of lengths by $s$ multiplies each coordinate of degree $d$ by $s^d$, with $x,v,dx$ of degree one and $w$ of degree two.

Here are details of completeness. In the tensor algebra on two letters truncated after degree five a path gives the product of the exponentials of its increments. Its word coefficients are iterated integrals in chronological order, by the exponential series on each segment. Pointwise products of prefix integrals use all shuffles with multiplicity (partition the product of the ordered simplices by order). Integration against $dx$ appends the first letter. Thus $w$ corresponds to the second letter followed by the first, and all fourteen quantities are linear tests on the corresponding homogeneous parts of the product.

By the Baker–Campbell–Hausdorff formula the logarithm belongs to the step-five free Lie algebra. For generators $U,V$ put $D=[U,V]$, $G=[U,D]$, $H=[V,D]$, and $R=([U,G],[V,G],[V,H])$. Use ordered lists
$$
 (U,V),\ (D),\ (G,H),\ R,\ ([U,R_i])_{i=1}^3\ \text{then}\ ([V,R_i])_{i=1}^3
$$
in respective degrees. They span by Jacobi, including $[U,H]=[V,G]$. For $U,V$ the $x,v$ letters, the determinants of the coordinate tests in each degree on these lists are $1,-1,-2,12,4608$. In each degree take the endpoints first, then (2) in displayed order with $x$ in place of $y$. For example in degree five the rows are
$$
\begin{pmatrix}
2&0&0&0&0&0\\0&-4&0&-4&0&0\\0&0&-6&0&-6&0\\
0&0&0&0&0&-24\\0&0&0&2&0&0\\0&0&0&0&-2&0
\end{pmatrix}.
$$
In the exponential of the logarithm the degree-$d$ part is the degree-$d$ log plus a polynomial in lower degrees. The coordinate map is therefore a triangular polynomial bijection with polynomial inverse on the exponential group. The straight path has all the required zeros. Changing $x$ to $x/T$ in the weights just multiplies rows by nonzero scalars.

For necessity on the physical networks, the same Lie lists in the original $X,Y$ letters stay independent degree by degree on the open four-spin unit-coupling chain. With the Hermitian doubled Hamiltonians and $[P,Q]_*=(PQ-QP)/(2i)$ the five minors of Zhang and Cui are
$$
 12,\ 12,\ 5184,\ 1504935936,\ -57508618497818867269632.
$$
See [check.py](check.py) for direct integer computations of both sets of determinants, including the selected Pauli rows. The scaling on each degree is common and nonzero and the change of generators is invertible. Taking formal logarithms therefore detects every failure of a free identity through degree five on this chain. Conversely the free identity specializes to every fixed network, with the required error by analyticity. No uniform remainder has been used.

## 3. A finite positive correction word

The following defines $K$ once for all. For $k=1,2,\ldots$ test whether **every** point in the fourteen-dimensional local coordinate box $[-1,1]^{14}$ is obtainable by at most $k$ segments of total length at most $k$. Use the finite disjunction of the three-letter strings of length at most $k$ and quantify nonnegative real lengths. Zero lengths are omitted. This is a sentence over the reals with rational polynomial data. On a segment of length $d$ and velocity $(a,c)$ replace
$$
 x\mapsto x+as,\quad v\mapsto v+cs,\quad
 w\mapsto w+a(vs+cs^2/2),\qquad 0\le s\le d ,
$$
using the initial values on the right, and integrate polynomials against $a\,ds$. Decide each sentence by effective real quantifier elimination. Take the first successful $k$ as $K$.

**Termination.** Work in the finite-dimensional exponential group of §2, and let $S$ be the semigroup of finite products at nonnegative times in the three directions. Its closure contains both signs of each generator because its negative is the sum of the other two, using the product limit $(e^{P/n}e^{Q/n})^n\to e^{P+Q}$. It consequently contains the entire group. For instance the commutator limit generates the one-parameter subgroup of each bracket from those of the two inputs, and the sum limit then gives the Lie span. These limits follow by taking the first nonzero terms in the truncated logarithm.

To see that $S$ contains an open set with bounded word size and length, the linear span of $\operatorname{Ad}_g V$ for $g\in S$ and $V$ a control is the full Lie algebra. The span contains the controls and is invariant under left multiplication of the prefixes in this formula, hence under $\operatorname{ad}_V$ by differentiation at zero. In a word map the right-translated derivative for a time variable is precisely its generator conjugated by its prefix. Starting with any current prefix $p$, the possible columns after appending a word $g$ span everything since $\operatorname{Ad}_p$ is invertible. Append such a word and then a variable positive segment increasing the column rank, repeating until rank fourteen. Earlier columns do not change. The submersion theorem on a bounded positive neighborhood gives the desired open set $O$. For each group element $g$, density supplies $p\in S\cap gO^{-1}$, so $g\in pO$. Compactness of the image of the coordinate box under the inverse coordinate map gives a finite subcover. This proves termination, including uniform bounds on both size and length.

In particular any specified list of local coordinates of absolute value at most $q\le1$ costs at most $K q^{1/5}$ in total length with at most $K$ segments. Divide each coordinate of degree $d$ by $q^{d/5}$, use the box, then scale the lengths back. At zero use the empty word.

An independent [explicit correction certificate](constructive.md) allows using $K=2\cdot10^{36}$ without a preliminary search. All arguments work with any such certified upper bound.

**Exact correction at fixed sites.** Reserve locations $y=1/4,1/2,3/4$ at which $v=w=0$. For residuals bounded by $\eta$ in all eleven tests, prescribe zero endpoint in all three coordinates to each correction word. For each integrand $w,v^2,v^3,v^4,w^2,wv^2$, prescribe its local integral at the three sites by solving the three moment equations on these nodes for the *negative* residuals, padding missing rows to degree two by zero. Set every available positive-power local moment to zero. The inverse Vandermonde has maximum absolute row sum 35 or less (use the coefficients of the three cardinal quadratics). Each chosen coordinate is at most $50\eta$ in magnitude. Translation of $x$ to $Ty_0+x_{\rm local}$ gives exactly the required macroscopic moments by binomial expansion. Since each word returns to $(x_{\rm local},v,w)=(0,0,0)$ it leaves all other tests elsewhere unchanged. When $50\eta\le1$ the additional backward length is at most $3K(50\eta)^{1/5}$.

## 4. The finite programs

Use the following deliberately loose size bounds. They serve to certify termination. Define
$$
\begin{aligned}
 B&=3K+2,\qquad A_0=256(1+B)^5,\qquad R=e/(100 A_0),\\
 G&=\lceil 1/R\rceil,\qquad H_0=\lceil 8 A_0^2/R^3\rceil,\\
 \sigma&=(e/(10^5 H_0))^{2/3},\qquad L_0=A_0/\sigma^2,\qquad
 d=e/[10^5 A_0^4(1+L_0)],\\
 J_0&=6\lceil L_0/d+1\rceil+6+K .
\end{aligned}                                                     \tag{3}
$$
In particular $0<\sigma<R/2$ and $8\sqrt\sigma<1$. The constants $G,H_0$ are counts and $d$ is a mesh bound.

* Use $G$ equal cells of length $\ell=1/G$ on $[0,1]$ with midpoints $a_i$. Choose nonnegative numbers $E_i,\lambda_i$ such that
$$
 \sum_i\lambda_i\le1,\qquad \sum_i E_i\le A_0,\qquad
 12 E_i\lambda_i^2\ge\ell^3.                                    \tag{4}
$$
Choose one more number $0\le D_0\le A_0$.
* Use up to $H_0$ paths called profiles, each starting at zero, with the three velocities of §2. A profile has at most $J_0$ segments, length at most $L_0+1$, and ends at $v=w=0$ with **free** end $x$. Assign it a point $a\in[0,1]$, with repetitions allowed. Its local high entries are $\int f\,dx$ for $f=v^2,v^3,v^4,w^2,wv^2$.
* For each high test $y^j f$ take the sum of $a^j\int f\,dx$ over profiles. Add $\sum_i a_i^j E_i$ if $f=v^2$, and $D_0$ if $f=w^2$. Require absolute value at most $e$ for each of these eight totals. There is no program constraint on $\int w\,dx$.
* Minimize the sum of profile **backward lengths**. This minimum is $P_e$.

The powers with $j=0$ are identically one. These are compact finite unions of real polynomial programs over algebraic numbers by §3. They are nonempty. Take $E_i=\ell/12$ and $\lambda_i=\ell$, $D_0=0$. Use three profiles at $0,1/2,1$, with all local coordinates zero except $\int v^2dx$ equal respectively to $-(1,4,1)/72$. Their total backward length is at most $3K$. Simpson quadrature cancels the continuous uniform moments of density $1/12$ through degree two. The midpoint replacement costs at most $2/G$ here. Thus $P_e\le 3K$.

## 5. From arbitrary words to a lower bound

We prove $P_e\le\liminf 2N^{2/3}z_5(N)$ for each fixed $e$. If the liminf is at least $B$ this follows already. Otherwise take a subsequence of feasible paths approaching it with $b\le B$, using near minimizers if necessary. Fix the resolution throughout this passage.

### 5.1. Uniform bounds

Use $\tau$ for the absolute length parameter. With $m=\sup |v|$, matching $\int v^2dx=0$ implies
$$
 2m^3/3\le \int_{\rm forward}v^2d\tau
   =\int_{\rm backward}v^2d\tau\le b m^2 .
$$
The first inequality follows by reaching a peak and returning with speed one in forward length and zero speed on backward segments. Thus $m\le 3B/2$ and $\int v^2d\tau\le 8 B^3$. With $h=\sup |w|$, the test for $w^2$ gives $\int w^2d\tau\le 2B h^2$. Also $h^2\le2\|w\|_2\|v\|_2$ by integrating $(w^2)'$. Hence $h\le8 B^2$. In particular
$$
 \int(v^2+w^2)d\tau\le A_0,\qquad
 \max(|v|,|w|,\operatorname{Lip}(v),\operatorname{Lip}(w))\le A_0.
$$
Uniformly $|x-\tau|\le2B$, so $y$ differs from $\tau/T$ by $O_B(1/T)$ even on backward segments.

### 5.2. Keep only finitely many excursions

Put $g=\max(|v|,|w|)$. Retain the closures of the components of $\{g>\sigma\}$ reaching at least $R$. Endpoints of each retained piece have $g\le\sigma$ since $v=w=0$ at both ends of the whole path. Each such component spends at least $R/(2A_0)$ at $g\ge R/2$. There are at most $H_0$ of them, with total length at most $L_0$. Assign to each the clipped initial time $\tau_{\rm start}/T$ in $[0,1]$. At fixed resolution replacing $y$ throughout that piece by its assigned point costs $o(1)$ in its high tests, uniformly in the original word. The integrands are bounded and the retained length is bounded independently of $T$.

Partition each piece into chunks of length at most $d$ using at most $\lceil L_0/d\rceil+1$ per piece. Replace all its switches within each chunk by at most six segments with the same three letter totals and the same increments of $(x,v,w)$. Here is why this is exact. The contribution to $\int v\,dx$ from each pair of distinct letters depends only linearly on the fraction of pairs of times in each order, plus fixed same-letter and starting terms. Pick one independent uniform time from the set of each present letter. Their ordering gives a random permutation. The expected $w$ increment for the corresponding grouped blocks, with the prescribed totals, is the original increment. It lies between the grouped minimum and maximum. Concatenate a fraction $s$ of the minimizing blocks and a fraction $1-s$ of the maximizing ones, scaling **every** length in each list by its fraction. Continuity and the endpoint values at zero and one suffice, also for one or two letters.

At a chunk start both paths agree. On either path $v,w$ differ from their starting values by at most $d,2A_0d$ respectively, and have magnitude at most $2A_0$. Each of the five high integrands differs from its initial value by at most $250 A_0^4 d$ by the product rule. The constant term integrates identically since the signed displacement agrees. Thus all replacements together cost at most $500 A_0^4 d L_0$ per high test.

To make each piece a profile, prepend a forward path from $(v,w)=(0,0)$ to its actual initial pair $(v_0,w_0)$. A triangle of slopes $+1,-1$ or $-1,+1$ and equal side durations $s$ returns to $v=0$ adding $\pm s^2$ to $w$. Choose it to supply $w_0-v_0|v_0|/2$, then ramp to $v_0$. At the end ramp back to zero and use a triangle to reset $w$. Each cap has length at most $4\sqrt\sigma$ and at most three pieces, and $|v|\le2\sqrt\sigma,\ |w|\le2\sigma$ there. These caps together contribute at most $128 H_0\sigma^{3/2}$ per high test. They use no backward length. Translation in $x$ has no effect on these integrands. All bounds in (3) now apply to the profiles.

### 5.3. What remains outside

Off the retained pieces $g\le R$. Drop $v^3,v^4,wv^2$ there with absolute test error at most $4 R A_0$ for all large $T$, since $|y|\le2$. For $v^2,w^2$ keep only the forward contributions, losing at most $4 B R^2$. Use the resulting $w^2$ integral as $D_0$. Allocate the remaining forward $v^2$ integral to $E_i$ by $\tau/T$ clipped into the grid. Midpoint replacement costs at most $2A_0/G+o(1)$ per test.

In each cell let $l_i$ be the total remaining forward length and $n_i$ its number of straight pieces, splitting intervals at all cut points. Then $l_i/T\to\ell$, since the total omitted length is bounded and the end excess is at most $2B$. Also $\sum n_i\le N+2H_0+G+1$. A piece of length $l$ at unit transverse speed costs at least $l^3/12$ by centering it about zero. Jensen gives $12 E_i n_i^2\ge l_i^3$ for each nonempty cell. Since $T^3=N^2$, in the limit $\lambda_i=\lim n_i/N$ obey (4) on any converging subsequence.

All program variables are bounded at fixed $e$. Take a common subsequence, padding with zero segments and fixing the finite letter lists. Endpoints and integrals are polynomial in lengths. The total limiting error in each high test is at most
$$
 500 A_0^4 d L_0+128 H_0\sigma^{3/2}+4 R A_0+4 B R^2+2A_0/G<e.
$$
The limiting profiles spend at most the limiting $b$. This proves the lower bound while allowing arbitrary fragmentation, an arbitrary number of tiny excursions and nonzero $w$ between large excursions.

## 6. From a program point to exact words

Fix $e$ and one minimizer. All numbers of profiles, their lengths, and their integrals, including the linear ones, are fixed as $N$ grows. We construct a word for **every sufficiently large integer** $N$. It will have enough unused intervals to apply §3.

### 6.1. Forward oscillations

A forward cycle has slopes $+1,-1,+1$ for durations $h/2,h,h/2$ or the negative of these slopes. From $v=0$ it returns to zero with no net change in $w$. Its length is $2h$, its $v^2$ integral is $2h^3/12$, and throughout it $|v|\le h/2$, $|w-w_{\rm start}|\le h^2$. Adjacent cycles with the same orientation share a letter at their junction.

A forward stretch of length $D\asymp T$ is filled with an even number $m$ of such cycles, $h=D/(2m)$, $m$ of order $N$. Use equal numbers of opposite orientations in consecutive paired groups, each group having at most $\lceil\sqrt m\rceil$ cycles, with the last pair equally shortened if needed. This takes $2m+O(\sqrt m+1)$ intervals after merging. Here $h=O(T^{-1/2})$. Starting at $v=w=0$ the weighted $w$ integrals tend to zero: the two groups are translates with opposite sign, their offset divided by $T$ tends to zero, and $\int|w|d\tau=O(Th^2)=O(1)$. The $w^2,v^3,v^4,wv^2$ tests tend to zero absolutely. The $v^2$ mass is exactly $D^3/[12(2m)^2]$.

Increase each $E_i$ to $\widehat E_i=E_i+e\ell/8$. Set $p_i=\sqrt{\ell^3/(12\widehat E_i)}$. Then $p_i<\lambda_i$ and $\sum p_i<1$, including when the original count constraint was tight. On each cell assign a fraction $p_i$ of the $N$ intervals to forward oscillations. A finite subdivision of the cell into positive macroscopic lengths $l$ uses $2m/N\to p_i l/\ell$ on each such stretch by rounding $m$ to an even integer. If its actual length is $D=lT+o(T)$, its limiting mass is $\widehat E_i l/\ell$. Thus the limiting cell masses are $\widehat E_i$. Replacing the actual weights by midpoint weights costs at most $2(A_0+1)/G+o(1)$; the increase itself costs at most $e/8$ at the midpoints.

### 6.2. The free linear moments and the diffuse square

Insert each profile at its assigned macroscopic location, starting from $v=w=0$. Its moments converge to the assigned weighted values. For $w$ the three limiting contributions have sums $b_j=\sum a^j\int_{\rm profile}w\,dx$ for $j=0,1,2$. They are finite but unrestricted. At the three sites of §3 choose constants $c_s$ solving $\sum_s s^j c_s=-b_j$.

Use forward slots of length $S=T^{1/3}$, each filled with $m=\lceil S\sqrt T\rceil$ cycles, so that $h=O(T^{-1/2})$. To set a baseline $w=p$ in a slot first use a triangle of side duration $\sqrt{|p|}$ of the appropriate sign, and reset with its opposite afterwards. The triangles take $o(1)$ length for the levels below. In a slot $v=O(T^{-1/2})$ and $w=p+O(1/T)$. At site $s$ use $p=c_s/S$. This supplies $s^j c_s+o(1)$ and a vanishing $w^2$ integral.

For $D_0$ use two successive slots at a single interior site with opposite levels $p=\pm\sqrt{D_0/(2S)}$. They give $D_0+o(1)$ for $w^2$ and no limiting linear moment, since the baseline integrals cancel and the weight variation times their absolute integral is $O(S^{3/2}/T)=o(1)$. Each slot costs $O(S\sqrt T)=o(N)$ intervals and zero backward length. All other high contributions from the slots and triangles vanish. These operations start and end at $v=w=0$.

### 6.3. Placement, budget and correction

For precision, sort the distinct cell boundaries, profile points and reserved sites, including 0 and 1. At an interior point $a$ first reach exactly $x=Ta$ by forward cycles, reserve a zero-displacement correction there if needed, then perform all profiles and slots at that point. Start the group at 0 at the initial endpoint. To place a group at 1, end the last forward stretch at $T$ minus the net $x$ displacement of that group. Every intervening stretch has positive length for all large $N$ and length $T$ times the corresponding macroscopic gap plus $o(T)$. The finitely many ties are handled as single groups. Local backtracking is permitted. The resulting endpoint is exactly $(T,0,0)$. The corrections can be chosen after computing the residuals, since they do not change the starting coordinates of later pieces.

The eleven residuals have magnitude below $2e$ for large $N$. Indeed the linear tests tend to zero and the high tests have error at most $e+e/8+2(A_0+1)/G+o(1)$. The count is at most $N\sum p_i+o(N)$ before correction, with backward length exactly $P_e$. Apply §3 with $\eta=2e$. At most $3K$ more intervals make all eleven residuals **exactly zero** for an additional backward length at most $3K(100e)^{1/5}$. Delete zero durations in the mathematical word, merge any adjacent equal letters, and scale forward durations by $1/T$ and backward lengths by $1/(2T)$ to recover physical dwell weights. They depend on $N$ and the chosen program data alone.

We have proved for every allowed $e$
$$
 P_e\le\liminf_N 2N^{2/3}z_5(N)
 \le\limsup_N 2N^{2/3}z_5(N)
 \le P_e+3K(100e)^{1/5}.
$$
The outer gap tends to zero. This proves existence and (1). Given any positive rational target width, choose $e$ so that the outer gap after division by two is less than half the width. Decide feasibility below a rational cost by quantifier elimination in §4, bisecting $[0,3K]$, and round the upper correction outwards to fit the remaining tolerance. This algorithm needs no convergence rate in $N$. The severe complexity of its finite programs limits its numerical use.

## 7. A check on strict positivity

The unit-speed forward intervals of total length at least $T$ cost at least $T^3/(12N^2)=1/12$ in the second moment. Section 5.1 bounds it by $9 b^3/4$. Thus $L\ge1/6$. The [starting note](https://github.com/DelicateNorman/dipolar-echo-overhead/blob/37968a0b8d591e712e735bb4a5c83ad0262bd55d/proof.md) gives the stronger lower bound $(337/900)^{1/3}$ and an upper bound $(32/(2-2^{3/5}))^{1/3}\simeq4.043$. The present proof of convergence does not use those bounds.

## 8. A short witness for a better upper bound

Use the following local parameters, unrelated to the mesh in (3):
$$
 h=\frac{68529}{100000},\quad d_*=\frac{2}{5h^3},\quad W=1-d_*,
 \quad s=\frac12\left(1+\frac{W(hW-h^3/3)}{2/3-h+h^3/3}\right),
 \quad q=d_*h-2/3>0 .
$$
Take the following half path followed by the same segments in reverse order, still with the original velocities. The arguments are **absolute lengths** as in §2.
$$
 X(h)\ Z(s/h)\ X(1-h)\ Y(1-h)\ Z((d_*-s)/h)\ Y(h).
$$
All lengths are positive. In the first half $v$ runs from zero to one and back with two backward segments at height $h$. It ends at $v=0,w=W$. Under reflection in the middle $v$ changes sign and $w$ stays the same, so the whole path ends at $v=w=0$. Its backward length is $2d_*/h$. Its signed integrals satisfy
$$
 \int v^2dx=-2q,\qquad \int v^3dx=0,\qquad
 \int v^4dx=2(2/5-d_*h^3)=0 .
$$
Also $\int wv^2dx=-\frac12\int w^2dv$. For $0<v<h$ the ascending and descending values of $w$ are $v^2/2$ and $W-v^2/2$. For $h<v<1$ they are $v^2/2-s$ and $1-v^2/2-s$. Integrating the descending square minus the ascending square gives
$$
 \int wv^2dx=W(hW-h^3/3)+(1-2s)(2/3-h+h^3/3)=0.
$$
The remaining moment $J=\int w^2dx$ satisfies $-1/10000<J<0$. This last sign matters. The exact rational check in [profile.py](profile.py) integrates the square of $w_{\rm in}+a(v_{\rm in}t+ct^2/2)$ against $a\,dt$ on every segment of velocity $(a,c)$, including the backward ones.

Use dyadic $e=2^{-j}$ with $j\ge7$, so $G$ is divisible by four. On successive quarters of the unit interval take the piecewise constant density $n=(114,99,92,95)/100$ of integral one. In a cell of value $n_i$ choose $\lambda_i=n_i\ell$ and $E_i=\ell/(12n_i^2)$, with equality in (4). Write
$$
 m_j=\int_0^1\frac{t^j}{12n(t)^2}\,dt\quad(j=0,1,2),
 \qquad a=\frac{m_2}{m_1},\quad b_1=\frac{m_1}{a},\quad b_0=m_0-b_1 .
$$
These are the moments of masses $b_0,b_1$ at $0,a$ through order two, with $0<a<1$ and both masses positive by strict Cauchy–Schwarz. Put one profile at each of these points with all lengths multiplied by $r_i=(b_i/(2q))^{1/3}$ respectively. Their quadratic moments cancel the continuous bulk moments. Replacing the latter by midpoint values costs at most $2m_0/G<e$. Set $D_0=-J(r_0^5+r_1^5)$, which is positive and below one. All other high tests vanish. The fixed profiles fit the size bounds for all sufficiently small dyadic $e$.

Consequently $P_e\le (2d_*/h)(r_0+r_1)$. Taking $e\to0$ in (1) and bounding the roots upwards by cubing rational numbers gives
$$
 L\le \frac{d_*}{h}(r_0+r_1)
 < \frac{d_*}{h}\frac{364807841+565704507}{10^9}
 =\frac{37220493920000000000}{22054518364776793281}
 <\frac{211}{125}=1.688 .
$$
This is a feasible limiting construction. No optimality of the two profiles or of the four densities is needed or claimed.
