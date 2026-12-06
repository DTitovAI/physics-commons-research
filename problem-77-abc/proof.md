# First returns, symbolic coding and transport

Let $\Phi^t$ be the flow on $(\mathbb R/2\pi\mathbb Z)^3$ with velocity

$$F(x,y,z)=(\sin z+\cos y,\ \sin x+\cos z,\ \sin y+\cos x).$$

A turn is $2\pi$ radians. Time is the time of this ODE. Entropy means the topological entropy of $\Phi^1$ with natural logarithms. For a lift $\tilde x$ in radians define the mean velocity, when it exists, by
$\lim_{t\to\infty}(\tilde x(t)-\tilde x(0))/(2\pi t)$.

**Claim.** There is a compact invariant set for first return to two open patches on $x+y=\pi/2\bmod 2\pi$ on which first return is topologically conjugate to the two-sided binary full shift. Every periodic sign word of length $n$ with $m$ plus signs has a periodic realization with winding $(n,n,2m-n)$ over its $n$ returns. The flow satisfies

$$ h_{\rm top}(\Phi^1)>0.043136289. $$

Every point of the closed triangle with vertices $(0.0622,0.0622,0)$ and $(0.0629,0.0629,\pm0.04)$ is the mean velocity of an individual tracer. No claim is made about the volume of this invariant set, the entropy of the volume measure or the optimal entropy bound.

## 1. What the computations certify

The common input is [transport.json](submission/transport.json). All ticks in this input have denominator $2^{52}$. The [upstream result](check_output.txt) certifies the four listed chains for the **32nd** return. The two loops have windings $(32,32,\pm32)$. The following claims use the individual covering relations inside these chains. A separate [interval calculation](intervals.md) verifies the covers again and proves derivative inequalities. [verify_graph.py](verify_graph.py) audits the exact finite graph, shift vectors and time sums. See [graph output](graph_output.txt) and [interval output](replay_output.txt).

Number the first 32 rectangles from 0 through 31 by their five binary digits, most significant first. Read 0 as $-1$ and 1 as $+1$. A word at return $i$ is $w_i=(s_{i-2},\ldots,s_{i+2})$. Its middle sign chooses one of two **disjoint** section patches. Each rectangle has a chain of auxiliary rectangles with two possible final links. The two terminal rectangles have the last four letters of the source followed by either possible sign. Those are exactly the 64 edges of the order-five binary shift graph. Every chain has at most 19 links, has no intermediate section hit and ends on the next section for a point realizing the chain. The two cross paths in the upstream file together traverse every edge exactly once. The two constant loops each repeat a single edge 32 times. This explains the common iterate in the file.

At each link use the normalized coordinates $(p,q)\in[-1,1]^2$ of the source and $(f,g)$ of the landing in the target plane. The transverse crossing exists continuously on the whole source, including where it lands outside the target rectangle. For the recorded sign $\epsilon$ we have
$\epsilon p f(p,q)>1$ on $p=\pm1$, and $|g|<1$ wherever $|f|\le1$.
The integer shift is fixed for each link. Along a realized chain all intermediate coordinates belong to their specified rectangles.

## 2. Existence and uniqueness

For a closed chain, solve the cyclic matching equations $x_{j+1}-H_j(x_j)=0$ in the product of the normalized squares, where $H_j=(f_j,g_j)$. First homotope every second output coordinate to zero. A boundary solution with an exit coordinate $\pm1$ is impossible by the next exit inequality. An entry coordinate $\pm1$ is impossible by the previous entry inequality. Next interpolate the first outputs to $2\epsilon_j p_j$, preserving the exit inequalities. The resulting linear cyclic system has only the zero solution since the product of the first-coordinate multipliers has modulus greater than one. Its degree is $\pm1$. Homotopy invariance gives an interior solution of the original system. This is the planar covering argument of [Zgliczyński and Gidea, Theorem 9](https://ww2.ii.uj.edu.pl/~zgliczyn/papers/wts/cov.pdf#page=11).

For an arbitrary two-sided sign sequence take periodic approximations agreeing on increasing central intervals. Compactness and continuity give a full realization by a diagonal limit, including the finitely many auxiliary coordinates per return. Actual first returns follow from the section exclusions and strict patch membership. This establishes existence without any derivative assumption.

For uniqueness the additional interval test encloses the Jacobian of each local hit map everywhere on the square. Write its rows as $(a,b)$ and $(c,d)$. Set

$$ A=\epsilon a-4|b|,\qquad D=|c|/4+|d|. $$

Everywhere $A>D$, $D<199/200$, and $A>24/25$ at auxiliary landings or $A>3$ at section landings. These bounds are local and use the same orientation on all subboxes of a link. They apply to **differences** by integrating along a line segment in the square. Indeed for $|\Delta q|\le4|\Delta p|$ the oriented first difference has modulus at least $|\Delta p|\int A$, and the second has modulus at most $4|\Delta p|\int D$, with the integrals over the unit parameter interval. Thus this cone is forward invariant. Every complete return expands its first difference by a factor greater than

$$3(24/25)^{18}>1.43881.$$

Two realizations of the same code follow the very same chain at every step. A nonzero difference in this cone at a section would grow beyond the bounded coordinates under forward iteration. If a section difference is outside the cone, every predecessor difference is outside by forward invariance. There $|\Delta q'|\le (199/200)|\Delta q|$, which gives unbounded backward growth. Both are impossible. This is uniqueness within the specified chains.

The space of complete realizations with their codes is compact by the same closed matching conditions. Projection to codes is a continuous bijection onto a compact Hausdorff space, so its inverse is continuous. Projection from codes to the present section point is injective because the flow is unique, future and previous first hits are intrinsic, and the visited patch reads the middle sign. Hence the image $K$ is compact and the first return on $K$ is conjugate to the full shift. Its roof time $\tau$ is continuous by the finite local crossing construction. This proof requires no global choice of a return map away from $K$.

## 3. Winding and entropy

For an edge from middle sign $s$ to middle sign $t$, the exact sum of the recorded lift shifts is

$$ (1+(s-t)/2,\ 1,\ (s+t)/2). $$

Consequently the accumulated shift over $n$ returns is
$(n+(s_0-s_n)/2,n,\sum_{i=0}^{n-1}s_i+(s_n-s_0)/2)$.
Actual displacement in turns also includes the difference of the terminal and initial points in their base charts. This difference stays bounded and vanishes for a periodic code over a period, proving the winding formula. Primitive words have their stated least return period by conjugacy. For any frequency $\rho$ of plus signs the limiting ratio of vertical to horizontal displacement is $2\rho-1$, also between section hits because speeds and return times are bounded.

On $K$ each flight takes between 15.652923546 and 16.395915680 time units, using outward rounding. The suspension embeds in the flow by following each point until its next hit. Two interiors cannot represent the same flow point since that would give an intervening section hit or two distinct previous hits at the same time. The fair Bernoulli measure on the code space assigns each five-letter word mass $1/32$. For each word take the larger sum of the upper endpoint ticks along its two outgoing chains. The sum of these 32 maxima is 2315754016063810617. Hence

$$\int\tau\,d\mu\le \frac{2315754016063810617}{32\cdot2^{52}} <16.068771426 .$$

The suspension of $\mu$ has time-one metric entropy $\log(2)/\int\tau\,d\mu$ by [Abramov's formula, Proposition 2.14](https://arxiv.org/pdf/1209.6542v3#page=11). The variational principle now gives the stated bound. The graph audit uses the first 16 positive terms of $2\operatorname{atanh}(1/3)$ as a rational lower bound for $\log 2$. Using only the worst flight gives the weaker bound $0.042275600$.

## 4. Mean velocities of individual trajectories

The two constant codes have return times in $(15.793,15.890)$. Each flight of the alternating code lasts more than $16.097$. Thus the three periodic mean velocities in the plane $(v,v,w)$ are

$$ P_\pm=(v_\pm,v_\pm,\pm v_\pm),\qquad P_0=(v_0,v_0,0), $$
$$ 0<v_0<M=1/16.097,\qquad L=1/15.890<v_\pm<U=1/15.793 . $$

The whole convex hull is realized by **single trajectories**. To see this, prescribe time weights $\lambda_i$ on the three periodic orbits, nonnegative with sum one. Let $T_i$ be each mean time per return and take return frequencies $\alpha_i$ proportional to $\lambda_i/T_i$. At stage $j$ concatenate runs of the three periodic codes of lengths $j\alpha_i$ rounded down to whole periods. Choose an arbitrary negative-time continuation. At the end of stage $J$ there are $O(J)$ boundaries among $J^2/2+O(J)$ symbols. For any fixed window radius the fraction of indices near a boundary goes to zero. The unfinished stage is negligible at arbitrary large indices. By uniform continuity the average roof therefore tends to $\sum\alpha_i T_i$, and the displacement per return tends to $\sum\alpha_i T_i P_i$. Bounded flight times and velocity extend the resulting time average $\sum\lambda_i P_i$ to all real times.

For $a=0.0622$ and $b=0.0629$ one has $M<a<b<L<U$. At $v=a$ the segments from $P_0$ to $P_\pm$ bracket $w=0$. At $v=b$ their vertical magnitudes exceed $L(b-M)/(U-M)>0.04$. Convexity gives the explicit inner triangle, including its edges. These rational comparisons are in the graph audit. All velocities refer to this ideal steady flow. They imply no claim of typical mixing.
