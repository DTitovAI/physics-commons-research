# From rank one over one field to finitely many closed Reeb orbits

Denis Titov · Independent researcher

## Theorem

Let $W\subset\mathbb R^{2n}$, $n\ge2$, be a smooth compact star-shaped domain, with the contact form induced by the standard radial Liouville form. Suppose all closed Reeb orbits, including iterates, are nondegenerate. If for a single field $K$ the total dimension of ordinary filtered symplectic homology satisfies
$$
                 \dim_K SH^t(W;K)=1\qquad(t>0),
$$
then the Reeb flow is dynamically convex and has **finitely many** prime closed orbits. It suffices to assume this at positive regular action thresholds. The grading is the standard filling grading.

This is the proposed converse in [PC-6266](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6266). The other direction is Theorem C of [CGG1](https://arxiv.org/abs/2410.13093). Thus, subject to the proof below, the rank-one condition is field independent in this setting. As a further consequence, Theorem A of [CGG3](https://arxiv.org/abs/2611.17542) gives exactly $n$ non-alternating primes and at most $\max(0,n-3)$ alternating ones. That theorem assumes finiteness. We use it only for this last consequence.

## 1. Inputs and strategy

We follow the notation and grading of [CGG2](https://arxiv.org/abs/2606.13372), especially Sections 2.2–2.3 and 5.2. An orbit is counted modulo time shift, with its covering multiplicity specified. A prime is counted once, independent of the number of iterates. The action is the period. All counts below refer to positive actions unless stated otherwise. There is a positive lower bound on periods by compactness and flow boxes. Up to any finite action there are finitely many orbits: an accumulating sequence would converge, after taking initial points and periods along a subsequence, to a periodic orbit. On a transverse section the corresponding return near that period has an isolated fixed point by nondegeneracy, including at iterates. This also gives isolation of each action value, which may be shared by several orbits.

Here are the symplectic inputs. They hold before any conclusion about the number of primes.

* At small positive action ordinary $SH$ has one generator in degree $n$. Ordinary filtered groups at regular finite cuts admit integral coefficients and the universal coefficient theorem. See [CGG1, Section 2.3, around (2.4)](https://arxiv.org/abs/2410.13093) and [CGG2, (2.7)](https://arxiv.org/abs/2606.13372). We write $SH^t$ for action below $t$ and $SH^{[a,b)}$ for an action window. At positive cuts there is the exact triangle of a window and the two sublevels.
* For an isolated positive action, the window term is the direct sum of the local groups over **all** orbits there. Over $\mathbb Q$ a good orbit of index $\mu$ contributes one generator in each of degrees $\mu,\mu+1$ in ordinary homology, and one in degree $\mu$ in equivariant homology. Bad orbits contribute zero over $\mathbb Q$. In ordinary homology over $\mathbb F_2$ **every** orbit contributes total dimension two. See CGG2, Section 2.2.3, the paragraph preceding (2.13) and (2.14)–(2.17). We need no calculation of equivariant homology over $\mathbb F_2$.
* Positive equivariant homology over $\mathbb Q$ has dimension one in each degree $n+1+2j$, $j\ge0$, and zero otherwise, by CGG2, (2.8). It is the direct limit of the positive windows, with the same exact triangles when one action is crossed.
* Ordinary $SH^\infty$ vanishes, and ordinary filtered structure maps across a sufficiently large fixed action difference are zero. See CGG2, Theorems 2.3 and 2.5. Indeed $W$ is displaceable in $\mathbb R^{2n}$, its completion in these coordinates. We will use this at characteristic two, with **no hypothesis on the filtered ranks there**.
* For a prime $x$, let $\Delta_x$ be its mean index. The standard strongly nondegenerate iteration formulas give
$$
 |\mu(x^k)-k\Delta_x|\le n-1,\qquad
 \mu(x^k)\ge k\mu(x)-(k-1)(n-1).
 \tag{1}
$$
For example, in [CGG3, (2.2)–(2.4)](https://arxiv.org/abs/2611.17542) one writes $\mu(x^k)=k h+e+2\sum_{j=1}^{e}\lfloor k\theta_j\rfloor$ with $0<\theta_j<1$, $e\le n-1$, and $\Delta_x=h+2\sum_j\theta_j$. All iterates are good for a non-alternating prime. For an alternating prime exactly the odd iterates are good.

CGG2, Theorem D(ii), assumes rank one over both $\mathbb Q$ and $\mathbb F_2$. We give the rational ordering argument here to isolate exactly what survives under a single rank hypothesis. The remaining issue is that even iterates invisible over $\mathbb Q$ can coincide in action. We bound their multiplicity using the displacement estimate over $\mathbb F_2$ and an average over multiples of a single action. The resulting arithmetic of periods is handled by a Fourier estimate.

## 2. The rational ordering

At a positive regular cut the rational rank is at most the rank over $K$, by universal coefficients. Indeed the integral sublevel groups are finitely generated, also seen by filtering through finitely many isolated actions with finitely generated integral local groups (the nondegenerate local circle with its orientation system). Each free summand gives a dimension over the field by the tensor term. Extension from the prime field preserves dimensions. It is odd: initially it is one and each local ordinary rational dimension is even. The exact triangle preserves this parity, with finitely many crossings before the cut. Thus the rational rank is one throughout. One may equally track Euler characteristic, since the two local degrees have opposite parity.

At a positive action let $V_-,V_+$ be the two ordinary rational sublevels immediately before and after. A crossing with $r$ good orbits has window dimension $2r$. By exactness
$$
 2r=\dim V_-+\dim V_+-2\,\mathrm{rank}(V_-\longrightarrow V_+).
 \tag{2}
$$
Hence there is at most one good orbit per action, and at such an action the map is zero. Crossings with only bad orbits leave the degree unchanged. If the previous generator has degree $d$, a good crossing contributes the degree $d+1$ mapping onto it and the degree of the new generator. Since the local degrees are $\mu,\mu+1$, there are precisely two possibilities:
$$
 (\mu,d_{\rm new})=(d+1,d+2)\quad\text{or}\quad (d,d).
 \tag{3}
$$
This is the rational part of the argument in CGG2, Lemma 5.4. In particular degrees $n+1+2j$ can each occur as good indices at most once, and no good index is below $n$.

Each degree $n+1+2j$ must occur as a good index by positive rational equivariant homology. For clarity, in the positive equivariant filtration we start with zero and a single good crossing in degree $k$ either creates one class in degree $k$ or kills one in degree $k-1$. This follows by exactness because the window group is one dimensional in degree $k$. A crossing in degree $n+1+2j$ is the only possible creator there. It must create a class that survives, since the direct limit in that degree is nonzero. Now a crossing of index $q=n+2j$, $j\ge0$, could not kill anything in $q-1$: either no class exists there ($q=n$), or the only possible class must survive. Nor could it create a class in $q$, as the only potential killer in $q+1$ must itself create, and the limit in $q$ is zero. This excludes the second possibility in (3), including the initial degree.

Consequently for the good orbits in strictly increasing action order,
$$
            \mu(x_i)=n-1+2i,\qquad i=1,2,\ldots .
 \tag{4}
$$
Every prime is good. From (1), $\mu(x^k)\ge n-1+2k$ for every prime and every $k$. This proves dynamical convexity, including the invisible even iterates.

## 3. Linear count with bounded error

Let $P_x$ be the period of a prime $x$ and $N(t)$ count good orbits with action **at most** $t$, counting each good iterate separately. The choice of endpoint for this count does not change any filtered convention above. Fix a prime $x_0$, which exists by (4). At every positive odd integer $k$, equations (1) and (4) give
$$
 \big|N(kP_{x_0})-k\Delta_{x_0}/2\big|\le n-1 .
$$
Monotonicity between successive odd multiples gives
$$
        N(t)=\rho t + D(t),\qquad
        \rho=\Delta_{x_0}/(2P_{x_0})>0,\qquad
        |D(t)|\le B\quad(t\ge0)                              \tag{5}
$$
for a finite $B$, for instance $n-1+2\rho P_{x_0}$. Comparing along the odd iterates of any other prime gives $\Delta_x=2\rho P_x$ as well. No assumption on the total number of primes has been made.

For any finite collection of primes its contribution to $N(t)/t$ tends to the sum of $1/P_x$ for non-alternating members and $1/(2P_x)$ for alternating members. Positivity and (5) imply
$$
                         S:=\sum_x 1/P_x\le 2\rho .              \tag{6}
$$
In particular even the count including bad iterates has summably controlled tails: primes in a subset $J$ contribute at most $t\sum_{x\in J}1/P_x$ below or at $t$. This estimate will justify both limiting averages.

There are at most $n$ non-alternating primes. Indeed for any finite subcollection simultaneously approximate the numbers $M/(\rho P_x)$ by integers $k_x$ with a common arbitrarily large positive integer $M$ so that $|2\rho k_xP_x-2M|<1$. This follows from simultaneous Dirichlet approximation or recurrence of a rotation of a finite torus, including periodic rotations. Then all these iterates are good and their indices lie strictly between $2M-n$ and $2M+n$ by (1). There are only $n$ available integers of the required parity there, and all the indices are distinct by (4).

## 4. No unbounded multiplicity at a single action

For $s>0$ write $m(s)$ for the number of all orbits at action $s$, including bad iterates. Choose $C>0$ strictly larger than the bar length bound over $\mathbb F_2$. We first show
$$
 m(s)\ \le\ \sum_{0<|a-s|\le C}m(a) \qquad(s>C).
 \tag{7}
$$
In this sum $a$ varies over positive actions. Choose regular $u<s<v$ close enough to $s$ that the only action between them is $s$. Also choose regular $l\in(s-C,u)$ and $r\in(v,s+C)$ with both $u-l$ and $r-v$ greater than the bar bound. This is possible by strict slack, choosing $u,v$ first sufficiently close to $s$. All groups in this paragraph use $\mathbb F_2$. The maps from $l$ to $u$ and from $v$ to $r$ vanish. The two exact triangles therefore give an injection in the first window and a surjection in the second, as follows.
$$
 SH^u\hookrightarrow SH^{[l,u)},\qquad
 SH^{[v,r)}_i\twoheadrightarrow SH^v_{i-1}.
$$
In the right arrow the connecting map takes window degree $i$ to sublevel degree $i-1$. We use only total ranks. The two outer windows have dimensions at most twice their orbit counts by the local direct sum and filtration. The middle window has dimension exactly $2m(s)$, bounded above by $\dim SH^u+\dim SH^v$. The outer windows exclude $s$ itself, proving (7). In particular multiplicity at the same action cannot pay for itself.

Fix $H>0$. Every orbit at $H$ contributes a distinct iterate at $jH$ for every positive integer $j$. Indeed the primes underlying different orbits at $H$ must be different. Thus $m(jH)\ge m(H)$. Apply (7) and average over $j=1,\ldots,J$, ignoring the finitely many initial $j$ with $jH\le C$. A prime of period $P$ contributes at most $2C/P$ to the limiting average on the right. Here is the precise argument.

* If $H/P$ is irrational, the fractional parts of $jH/P$ are equidistributed. The period-one function counting all integer offsets at distance strictly positive and at most $C/P$ is bounded and Riemann integrable, with integral $2C/P$ by periodization. Positive iterates suffice once $jH>C$.
* If $H/P=A/B'$ in lowest terms, one cycle gives all residues modulo $B'$. Counting nonzero integer offsets on this finer grid gives exactly $2\lfloor B'C/P\rfloor/B'$ on average for the periodized function. Indeed $B'k-jA$ runs once through all integers as $1\le j\le B'$ and $k\in\mathbb Z$. Excluding zero is essential.

For a tail of primes $J_0$, each period multiple in $(0,JH+C]$ belongs to at most $1+\lfloor 2C/H\rfloor$ of the windows. Its entire contribution divided by $J$ is bounded by
$$
 (1+\lfloor 2C/H\rfloor)(H+C/J)\sum_{x\in J_0}P_x^{-1}.
$$
For fixed $H$ this tends uniformly to zero as the tail recedes, by (6). We may therefore take the limit using the individual estimates and obtain the **uniform multiplicity bound**
$$
                  m(H)\le 2CS\le4C\rho\qquad(H>0).             \tag{8}
$$

Partition primes by rational ratios of periods. Every finite subset of a single class has a common positive multiple of its periods. Equation (8) applied there proves that each class is finite with cardinality at most $2CS$. In particular an infinite sequence of distinct primes with successively doubled periods is impossible.

## 5. Fourier obstruction to infinitely many classes

By Section 3 at most $n$ classes contain a non-alternating prime. In each other class choose a prime of **maximum period** $P$. This is possible by (8). Set $\xi_P=1/(2P)$.

For any fixed $\xi>0$ integration by parts for the counting step function gives
$$
 2\pi i\xi\,\frac1T\int_0^T D(t)e^{-2\pi i\xi t}\,dt
  =\frac1T\sum_{\substack{0<A(x_i)\le T\\x_i\ \mathrm{good}}}
         e^{-2\pi i\xi A(x_i)}+o(1).
 \tag{9}
$$
The boundary term is $O(B/T)$, and the constant drift in $dD$ has vanishing average against the exponential. For an alternating prime of period $Q$ the orbit sum runs over $(2k+1)Q$, $k\ge0$. Its limiting average per unit time is zero unless $2\xi Q$ is an integer, by the geometric sum. If resonant, it is $e^{-2\pi i\xi Q}/(2Q)$. For a non-alternating prime the corresponding condition is $\xi Q\in\mathbb Z$ and the resonant value is $1/Q$. The interchange with summation over primes is justified by the absolute tail bound following (6).

At $\xi_P$ no prime outside the chosen class resonates. Inside it resonance requires $Q/P$ a positive integer. Maximality forces $Q=P$, and distinctness of good actions gives just one such prime. Thus the right hand side of (9) tends to $-1/(2P)$. In particular
$$
       \lim_{T\to\infty}\frac1T\int_0^T D(t)e^{-2\pi i\xi_P t}\,dt
       =-\frac1{2\pi i}.
 \tag{10}
$$
The magnitude does not decay with the period.

The frequencies chosen for different classes are distinct. For any finite set $E$ of these frequencies, let $c_\xi$ denote their means (10). Expand the nonnegative mean square of $D(t)-\sum_{\xi\in E}c_\xi e^{2\pi i\xi t}$. The distinct exponentials are orthogonal in the limit of these means, even without any uniform frequency separation. Hence
$$
 \frac{|E|}{4\pi^2}=\sum_{\xi\in E}|c_\xi|^2
 \ \le\ \liminf_{T\to\infty}\frac1T\int_0^T|D(t)|^2\,dt\le B^2.
$$
This applies to every finite subset, so there are only finitely many classes consisting entirely of alternating primes. Together with (8) and the bound on the other classes this proves finiteness of all primes and completes the proof.

## 6. Checks on the logical dependencies

* Without (7), progressions of odd multiples of $2^jP$, $j\ge0$, exactly partition the positive multiples of $P$. Their combined discrepancy is bounded. Good-action counting alone cannot rule them out.
* In (7) the absence of a second rank assumption is crucial. The ordinary mod-two groups in neighboring windows can have arbitrary dimension. Only a fixed shift killing the maps and visibility of each iterate are used. In (8) the interchange uses fixed $H$ first. The final bound is independent of it.
* The Fourier argument uses partial sums over **primes** with the unweighted count per unit time, before dividing by $\xi_P$. Summability is needed separately at each fixed frequency. No uniformity as $\xi_P\downarrow0$ is being claimed.
* The assumption on one field enters solely to obtain rational rank one. Equivariant homology is used over $\mathbb Q$ only. Neither the two-field conclusion of CGG2 nor an implication from rational rank one to mod-two rank one is a premise. The latter implication follows afterwards from CGG1, Theorem C.
* The argument proves the converse criterion. The general assertion that every dynamically convex pseudo-rotation has exactly $n$ primes in arbitrary dimension lies outside this conclusion.
