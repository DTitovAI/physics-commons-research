# Local to global compatibility on the reflection tree

Denis Titov (DTitovAI) · [PC-91626](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91626) · Partial result following [#16075](https://github.com/OpenRSI-Foundation/physics-commons/issues/16075)

## 1. Results and scope

For the three independent Haar-conjugated balanced reflections $A_i$ in even dimension $d$, let $\tau_d$ denote the best visibility for an eight-outcome parent with first moments $t A_i$. Write $L$ for the deterministic almost sure limit. The existence and computable characterization are from [T]. The issue here is quantitative. All unsubscripted logarithms are natural.

Let $\Gamma$ be the free product of three groups of order two. Use word distance on its tree, $B_n$ the ball of radius $n$ about the identity $e$, and $\pi(w)$ the set of letters appearing oddly. The upper optimization $u_n$ in [T] maximizes $0\le t\le1$ over real inversion-symmetric $f$ on $B_{2n}$ with
$$
 [f(x^{-1}y)]_{x,y\in B_n}\succeq0,\qquad
 f(w)=\begin{cases}
 {\bf1}_{w=e}&\pi(w)=\varnothing,\\
 t\,{\bf1}_{w=i}&\pi(w)=\{i\}.
 \end{cases} \tag{1}
$$
Here $i$ also denotes the one-letter word. No values of the other four parities are prescribed. The lower optimization $V_r$ of [G] requires the same equations and positivity on the whole tree, with $f$ supported on $B_{2r}$. In particular $V_r\le L\le u_n$. For the first inequality, apply the sign characters to the positive finite convolution. Strong convergence [CM] transfers its eight lower spectral bounds up to $o(1)$, after which adding a common scalar and normalizing gives the parent. The second inequality follows from the trace Gram matrices in §5 for fixed $n$.

**Theorem 1.** From any feasible point of (1) we construct a lower certificate of degree at most $n$. In particular
$$
 0\le u_n-V_{\lceil n/2\rceil}
 \le (1+o(1))\,u_n\frac{\log n}{n}. \tag{2}
$$
The explicit multiplier in (5) works at every radius. The coefficient one is optimal for the **specified radial transfer and scalar repair**, as proved in §4. This is a bound on guaranteed transfer loss. The actual difference of optimal values could be smaller. No polynomial running time in $n$ is claimed.

**Theorem 2.** Almost surely, for any coupling across the even dimensions,
$$
 \limsup_{d\to\infty}\frac{\log d}{\log\log d}(\tau_d-L)\le L\log 2,\qquad
 |\tau_d-L|=O\left(\frac{\log\log d}{\log d}\right). \tag{3}
$$
The lower side of the absolute estimate uses [Q, §4].

The previous deterministic upper error in [G, §6] was $O((\log n)^{4/3}/n^{2/3})$. Its lower error was already $O((\log n)/n)$. The previous upper deviation in [Q] was $O((\log\log d)^{4/3}/(\log d)^{2/3})$. We improve the upper sides and connect the two optimizations directly. We do not improve the numerical bracket $0.612151094934\le L\le\sqrt{3/8}$ of [G] or determine whether its top endpoint is attained.

## 2. Using only compressions that are given

Fix an end of the tree. For each vertex $z$ let $D_z$ consist of the vertices whose ray to the end visits $z$ in at most $n$ steps, including $z$. The kernel $K_z$ on $D_z$ with entries $f(x^{-1}y)$ is defined and positive by (1), using left translation to the root. Furthermore $K_z\preceq 8I$. In a Gram realization each of the eight parity classes has orthonormal vectors, so apply Cauchy–Schwarz to the eight partial sums.

For a real positive semidefinite matrix $P$ on depths $0,\ldots,n$ define $T(P)$ by summing over $z$ the matrices
$$
 [P_{d(x,z),d(y,z)}f(x^{-1}y)]_{x,y\in D_z}
$$
extended by zero. Every finite compression uses only finitely many terms. Factor $P$ into rank-one summands and apply the bounds on $K_z$ after diagonal multiplication by the depth weights. Each vertex has one ancestor at each depth. Thus
$$
 0\preceq T(P)\preceq8\operatorname{Tr}(P)I.
$$
Extend $T$ linearly to symmetric matrices. Take a real sequence $\phi$ supported on $0,\ldots,n$, with $\phi_0=1$, and use the tree Hankel difference from [HSS],
$$
 H_{ij}=\phi_{i+j}-\phi_{i+j+2},\qquad
 \eta=\operatorname{Tr}H_-,\qquad H=H_+-H_- .
$$
Both parts are positive and $\operatorname{Tr} H=1$. If $a,b$ are the distances from $x,y$ to their first common ancestor, then $a+b=d(x,y)$. The common ancestor sum telescopes:
$$
 \sum_{j\ge0} H_{a+j,b+j}=\phi_{a+b}.
$$
Indices outside the depth range are zero. For distances exceeding $2n$ take the resulting entry to be zero without evaluating $f$. This cancels the arbitrary choice of end. Therefore the radial product kernel, taken as zero beyond distance $n$, is bounded below by $-8\eta I$. If $\phi_1\ge0$, the function
$$
 \widetilde f(w)=
 \frac{\phi_{|w|} f(w)+8\eta {\bf1}_{w=e}}{1+8\eta} \tag{4}
$$
is globally feasible at $t\phi_1/(1+8\eta)$. No positive extension of the original local kernel was assumed. The end construction is related to the radial multiplier method of [HSS] and the overlapping forms in [G]. Here the input need only be positive on the indicated ball.

## 3. A finite taper

Take $n\ge1$, $0<q<1$, and
$$
 c=\left(\sum_{0\le 2j\le n}q^{2j}\right)^{-1},\qquad
 \phi_k=c\sum_{j\ge0:\ k+2j\le n}q^{k+2j}.
$$
Then $H_{ij}=c q^{i+j}{\bf1}_{i+j\le n}$. With $m=2^{\lceil\log_2(n+1)\rceil}$ the following ratio is certified without eigensolving:
$$
 V_{\lceil n/2\rceil}\ge
 \frac{\phi_1}{1+8E}u_n,\qquad
 E=c q^{n+1}\frac{m}{2}\log_2 m . \tag{5}
$$
Indeed $H$ is a positive rank-one matrix with the region $i+j>n$ deleted. Its negative trace is at most the trace norm of the deletion, by testing on the negative spectral projection. Reverse the column order on $0,\ldots,n$. The deleted region becomes the strict lower triangle $i>j'$ with entries $c q^i q^{n-j'}$. Embed in a square of side $m$, zero outside the active square. Recursively split each diagonal square into four equal squares. Retain its bottom left square and recurse in the two diagonal squares. At each depth the retained squares have side lengths summing to $m/2$. Each restricted square has rank at most one, with trace norm equal to Frobenius norm and at most its side times $c q^{n+1}$. There are $\log_2 m$ depths. This proves (5), using $E$ in place of $\eta$ in (4).

For large $n$ choose $q=\exp[-(\log n+3\log\log n)/n]$. Then $q^n=1/(n\log^3 n)$ and $c=O((\log n)/n)$. Consequently $E=O(1/(n\log n))$. We have $\phi_1=q$ for odd $n$, and $\phi_1=q(1-c q^n)$ for even $n$. This gives (2).


## 4. How much can this repair retain?

For the normalized real sequences of §2 with $\phi_1\ge0$ define
$$
 R_n=\sup_{\phi}\frac{\phi_1}{1+8\operatorname{Tr}H_-}.
$$
We prove $\lim n(1-R_n)/\log n=1$. This comparison uses exactly the negative-trace penalty of (4). We make no assertion of optimality over nonradial procedures, over other repairs, or for the global multiplier norm on a regular tree.

Extend matrices by zeros. Cauchy–Schwarz for $H$ against $|H|$ gives
$$
 \phi_k^2=\left(\sum_{i\ge0} H_{i,i+k}\right)^2
 \le (1+2\eta)(\phi_{2k}+2\eta).
$$
In fact the sum of the diagonal entries of $|H|$ starting at $k$ is at most $\phi_{2k}+2\eta$, since $|H|=H+2H_-$. Also $|\phi_k|\le1+2\eta$ by the same argument using the full trace twice. Thus, for $\eta\le1/4$,
$$
 \phi_{2k}\ \ge\ \phi_k^2-5\eta . \tag{6}
$$
Put $\delta=1-\phi_1$ and $D=\max_i H_{ii}$. The sharper undiluted inequality at $k=1$ gives
$$
 H_{00}=1-\phi_2\le 1-\phi_1^2/(1+2\eta)+2\eta
 \le 2\delta+4\eta .
$$
Here $\phi_1^2/(1+2\eta)\ge 2\phi_1-(1+2\eta)$. The Hankel relation $H_{ii}=H_{0,2i}$ implies
$$
 D^2\le(H_{00}+2\eta)(D+2\eta),\qquad
 D\le H_{00}+4\eta\le 2\delta+8\eta .
$$
For the middle bound use $D\ge0$, $H_{00}+2\eta\ge0$ and solve the quadratic or substitute the proposed upper bound. In particular, for any even $k$,
$$
 \phi_k\ge1-k(\delta+4\eta). \tag{7}
$$

Suppose for some fixed $0<\epsilon<1$ that along an unbounded sequence of radii there are transfers with loss
$$
 \ell=1-\phi_1/(1+8\eta)\le(1-\epsilon)\log n/n .
$$
Since $\phi_1\le1+2\eta$, this implies $\eta=O(\log n/n)$ and $0\le\delta+4\eta\le(1+8\eta)\ell$. Choose $j$ so $(\log n)^2\le n/2^j<2(\log n)^2$ and let $k$ be the least even integer strictly exceeding $n/2^j$. Thus $n<k2^j=(1+o(1))n$. Set
$$
 b=1-k(\delta+4\eta)-10\eta.
$$
For large $n$, $0<b\le1$ and $-\log b^{2^j}\le (1-\epsilon/2)\log n$. Indeed $1-b=O(k\log n/n)=o(1)$, and $2^j\eta=O((\log n)/k)=o(1)$.

For $0\le i\le j$ write $x_i=\phi_{k2^i}$, $y_i=b^{2^i}$. By (7), $x_0\ge y_0+10\eta$. Whenever $y_i\ge3/4$ and $x_i\ge y_i+10\eta$, (6) gives $x_{i+1}\ge y_{i+1}+10\eta$. If there is a first $i_0$ with $y_{i_0}<3/4$, then $2^{j-i_0}=O(\log n)$ because $y_j\ge n^{-1+\epsilon/2}$. In the remaining steps the deficit $(y_i-x_i)_+$ at most doubles and adds $5\eta$ by (6) and $y_i\le1$. This also holds if $x_i<0$, since $y_i^2-x_i^2\le 2(y_i-x_i)_+$. Hence
$$
 x_j\ge n^{-1+\epsilon/2}-O(\eta\log n)>0 .
$$
This contradicts the support, and proves the lower bound on loss. Section 3 supplies the reverse bound.

## 5. From words to the random dimension

We give the quantitative details of the upper side, stating the probabilistic inputs so the dependence on previous work is explicit. Use [Q, §2, (4)] for scalar words and the product Haar concentration in [Q, §§3–4]. For a nonidentity reduced word of length $h$ the normalized trace has zero free mean and satisfies $|\mathbb E\operatorname{tr}_d A_w|\le Ch^{16}/d^2$ for $d\ge Ch^4$. Indeed the polynomial has trace bounded by one in every dimension and the fixed-word free trace vanishes. Its real normalized trace is $2h/\sqrt d$-Lipschitz in product Hilbert–Schmidt distance by telescoping. Therefore deviations of size $a$ have probability at most $2\exp(-c_0d^2a^2/h^2)$ for an absolute $c_0>0$.

Take
$$
 n=\left\lfloor\log_2 d-6\log_2\log d\right\rfloor,\qquad
 a=(\log d)^2/d
$$
for large $d$. There are $O(2^{2n+1})$ words of length at most $2n+1$. The expectation bound is $o(a)$ uniformly there. A union bound and summability give, eventually almost surely, absolute real normalized traces at most $2a$ for all nonidentity words in this range.

For any parent $G_s$ at the optimum put $\chi_s(w)=\prod_{i\in\pi(w)}s_i$ and $f_d(w)=\operatorname{Re}\sum_s\chi_s(w)\operatorname{tr}_d(G_s A_w)$. The matrix at $x^{-1}y$ is a real Gram matrix from $\bigoplus_s\chi_s(x)A_xG_s^{1/2}$. On parity zero and singleton parities the first-moment conditions give respectively the real traces of $A_w$ and of $\tau_d A_iA_w$. Replacing only those entries by (1) at $t=\tau_d$ therefore costs at most $\Delta=2a|B_n|=O((\log d)^{-4})$ in operator norm. Add $\Delta I$ and divide by $1+\Delta$. This proves
$$
 \tau_d\le (1+\Delta)u_n .
$$
By (2), $u_n-L\le (1+o(1))u_n\log n/n$. As $u_n\to L$ and $n\sim\log d/\log 2$, the first part of (3) follows. Together with the lower rate in [Q, §4] this proves (3).

## References and verification

- [T] D. Titov, [#16075, fixed proof](https://github.com/DTitovAI/physics-commons-research/blob/81ac484e65387040d45b3954b29558f7016a1644/pc-91626/proof.md), (1) and §§2–4.
- [G] [#16112, fixed proof](https://github.com/gitchw/physics-commons-contributions/blob/6408e2d8de73c7dea896291493a511ca6a2cb635/pc91626/proof.md), §§2–3, 5–6.
- [Q] Q. Qian, [#16538, fixed proof](https://github.com/QingyunQian/OpenProblemHunter/blob/9693fbf6afc72ebbc360d2a7fd3e6feb27a077ad/problems/quantum-information/PC-091626-random-threshold-dimension-rate/submission/solution.md), (1), (4), §§3–4. The dimension corollary uses its trace estimate, concentration input and lower bound. The deterministic argument in §§2–4 does not need its random-matrix estimates.
- [HSS] U. Haagerup, T. Steenstrup and R. Szwarc, [Schur multipliers and spherical functions on homogeneous trees](https://arxiv.org/abs/0908.4424), radial Hankel representation.
- [CM] B. Collins and C. Male, [The strong asymptotic freeness of Haar and deterministic matrices](https://arxiv.org/abs/1105.4345), Theorem 1.4. See also [Bluhm, Lancien and Nechita](https://arxiv.org/abs/2507.20600) for the measurement problem.

The [exact checks](check.py) test ancestor cancellation, triangle partitions, a finite lower certificate and the scalar recurrences. The asymptotic proofs are analytic.

