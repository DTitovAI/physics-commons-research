# A marked return at small energy in the Hénon–Heiles system

## Results and scope

Write $P$ for first return to $x=0,\ p_x>0$ in the bounded component, with coordinates $(y,p_y)$. Entropies below use natural logarithms **per return**, not per unit of flow time. The Hamiltonian is $(p_x^2+p_y^2+x^2+y^2)/2+x^2 y-y^3/3$. All windows are closed affine images of $[-1,1]^2$, in coordinates given by the two columns $u,s$ in the files. The first direction is the exit direction.

1. The [primary file](submission/certificate.json) at $E=129/2500=0.0516$ has 200 disjoint windows, a 200-cycle and one self-loop. The unmodified task program accepted all 201 edges and certified $h_{\rm top}(P)\ge 0.018899$. The graph itself gives $h_{\rm top}(P)>0.01968789$.
2. **Additional result requiring mathematical review.** Throughout $|E-129/2500|\le 10^{-30}$, the marked itineraries below give $h_{\rm top}(P)>0.02199011$. They also give at least two different periodic orbits of $P$ of every least period $n\ge200$. This uses a separate interval calculation, reversed paths and [overlapping connector windows](connectors/certificate.json). The connectors are auxiliary proof data. They are ineligible as a single scoring graph.
3. A different [two-junction file](two-stops/certificate.json) at $277/5000=0.0554$ passes all 202 tests. The program gives 0.033984. The graph and separate band calculation give $h_{\rm top}(P)>0.03398717$ for $|E-277/5000|\le10^{-28}$.

The two tiny intervals are separate. The proof gives no inference about the gap, an onset of chaos, arbitrarily low energies, positive area of chaotic trajectories or the optimal benchmark value.

## 1. Verification inputs

Use the first-return and covering hypotheses of OpenPhysics-Bench problem 30. At each energy in question the section domain has $y<1$ and $2E-y^2-p_y^2+2y^3/3>0$. The task supplies existence, continuity and injectivity of the return there. Reversing time and reflecting $x$ gives the section involution $R(y,p_y)=(y,-p_y)$ with $P^{-1}=RPR$.

For a forward covering let $f$ denote the coordinate expression of $P$ from one window into the coordinates of the next, defined on the entire source square. The verification predicates in the task imply

* the two vertical edges go strictly to opposite sides of the target strip $|a|\le 1$,
* whenever the image of the middle horizontal segment is in this strip it has $|b|<1$,
* the image of the square misses both entry edges $|a|\le1,\ |b|=1$.

For the last assertion, the image boundary avoids both entry edges. The two entry midpoints have inverse images outside the source. Each entry segment is connected and the image is a closed embedded disk, which proves avoidance of the entire entry set.

The unmodified program checks the point energies. For the uniform statement [band.py](band.py) uses the interval routines of that same authorized library, without invoking scoring. In each new engine the enclosure of $2E$ used to lift a segment to the energy surface is set to

$$
[2^{-Q}\lfloor 2^{Q+1}E_{\min}\rfloor,\quad
2^{-Q}\lceil 2^{Q+1}E_{\max}\rceil].
$$

This works because the only energy input to the propagation is the additive term $2E$ under the positive square root for $p_x$. Subsequent full Hamiltonian equations, return tests and the coordinate forms do not use $E$ as a separate scalar. The inverse calculation uses the very same lift after reflection. The closed section-domain test is made at the lower endpoint, sufficient by monotonicity below $1/6$. Disjointness is independent of energy. Thus the interval remainder bounds enclose all energies at once, with no interpolation between sample orbits. The implementation checks both inverse witnesses and all five forward segments with opposite exit signs for every edge. It requires disjointness and a branching graph for each of the two primary calculations. In the connector-only calculation **only** the domain and covering tests are needed. See [three runs](bands.jsonl) for library digest, radii and counts. This extension depends on the correctness of the supplied interval engine, just as the point verification does.

## 2. Why mixed forward and inverse chains have periodic realizations

A covering as above admits a homotopy to $(a,b)\mapsto(\sigma 2a,0)$, $\sigma=\pm1$, always keeping the source exit sides out of the target and the whole image away from the target entry edges. First evaluate $f(a,(1-t)b)$ so the image shrinks to the middle path. Then contract its vertical component to zero. In the strip the path was already strictly between the entry edges, and outside the strip the horizontal component does not change. Finally linearly interpolate the first coordinate to $\sigma 2a$ with the correct endpoint signs.

Write $H^*$ for the reflected window with its axes exchanged, explicitly $(Rc,Rs,Ru)$. A forward edge $H\to K$ supplies a step from $K^*$ to $H^*$ specified **by the inverse equation**. Indeed $P^{-1}$ from $H^*$ to $K^*$ is $P$ in the old coordinates with both axes exchanged. Thus it has the preceding homotopy with horizontal and vertical roles exchanged. This construction does not assume a forward covering follows from its inverse.

For a cyclic list of $m$ steps use separate variables $z_i=(a_i,b_i)$ in the $m$ source squares, indices modulo $m$. For a forward step impose $z_{i+1}-f_i(z_i)=0$ and for an inverse step impose $z_i-g_i(z_{i+1})=0$. Each equation has two components. Throughout the simultaneous homotopy no solution is on the product boundary. Indeed $|a_i|=1$ is ruled out by step $i$, either as a forward exit or as an inverse target entry. Likewise $|b_i|=1$ is ruled out by step $i-1$. At the end, a forward step imposes $a_{i+1}=\pm 2a_i,\ b_{i+1}=0$. An inverse step imposes $a_i=0,\ b_i=\pm 2b_{i+1}$. These imply $|a_i|\le |a_{i+1}|/2$ and $|b_{i+1}|\le |b_i|/2$ at every index. The terminal linear system is invertible. Its Brouwer degree is $+1$ or $-1$ and is unchanged by the homotopy. A zero at the original end realizes the required periodic orbit, even if auxiliary sets overlap or repeat.

## 3. Switches, markers and entropy

The positive excursion begins at $X$, visits $A_0,\ldots,A_{198}$, then returns to $X$ in 200 steps. It may wait at $X$ via the self-loop. The negative one is the inverse-equation chain of Section 2 in reversed order with starred windows. It starts and ends at $Y=X^*$ and may wait there. The additional forward chains from $X$ to $Y$ and back take 11 and 13 steps respectively. They were found by interpolating the four side distances from an approximate saddle in geometric progression in its tangent coordinates. The final test uses the actual rational windows, independently of this heuristic.

Mark $A_{99}$ and $A_{99}^*$ by different letters. They occur exactly 100 steps after their respective departures. [exact.py](exact.py) checks with rational separating axes that each mark misses all other disjoint-chain windows, all windows in the other excursion and all connector windows, including both waiting locations. It also checks endpoint identification, every adjacency list and the orientation exchange. In particular the distance from either marked square to any other possible square is bounded below by a common positive constant. Overlaps away from the marks cause no counting ambiguity.

Consider cycles of excursions beginning with a positive departure at time zero. After each excursion wait an arbitrary $k\ge0$ steps in its own junction. Then either depart again with the same sign or switch via the prescribed connector and depart immediately. End the cycle at the next positive departure at the chosen final time $N$. The list of marked times and signs on $[0,N)$ determines the entire prescription. Indeed it gives the departure times by subtracting 100, and the sign change fixes the connector length, leaving a unique wait. Different lists are separated for $N$ iterates by the common distance above. All these orbits lie in a common compact invariant set, for instance the closure of their full periodic orbits in the finite union of windows in the section domain.

Let $C_N$ count these lists, allowing any positive number of excursions. A cycle with $2j$ changes has $j$ switches in each direction and total switch length $24j$. For enumeration one can charge 12 per change, even though the two physical delays are unequal. Put $f=z^{200}/(1-z)$ and $g=z^{212}/(1-z)$. The series for $C_N$ is

$$
\sum_{N\ge1} C_N z^N = \sum_{m\ge1}\frac{(f+g)^m+(f-g)^m}{2}.
$$

The right side retains exactly the choices with an even number of changes. At the unique $r\in(0,1)$ with $r+r^{200}+r^{212}=1$, $f+g=1$ and $|f-g|<1$. Hence the series diverges there and $\limsup_N N^{-1}\log C_N\ge-\log r$. Separated-set entropy proves the claimed bound. One excursion and $n-200$ waits in either orientation produces a point with exactly one mark in $n$ steps. Its least period must be $n$, since repeating a shorter period would repeat the mark. The two signs distinguish two orbits even up to time shift.

The primary graph alone has return alternatives of lengths 1 and 200. In the two-junction graph each of two vertices has one wait step and a chain of length 100 to the other vertex. In the latter case a positive eigenvector with equal values at the junctions gives $\lambda^{-1}+\lambda^{-100}=1$ by propagation along the chains. The analogous equation has exponent 200 for the primary graph. All three strict decimal lower bounds follow by substituting the stated $h$ in the corresponding sum of $e^{-kh}$ terms and checking that the sum exceeds 1. The code uses degree 43 Taylor lower polynomials at zero with positive order-44 remainder and exact rational arithmetic.

## 4. Search and limits

Two approximate hyperbolic section points are joined by arcs obtained with reversibility, rotation by $120^\circ$ and shooting. A fast Taylor stepper and complex-step return derivatives give tangents. A second, two-component floating point stepper resolves the small gaps. Transport one vector forward and the other backward. With these bases $W_i$ the linearized maps in moving coordinates are close to the identity. For the search, project the local quadratic term through $W_{i+1}^{-1}$ and sum absolute contributions times both half-widths. Add the resulting reserve backward in the exit widths and forward in the entry widths. In the single excursion, shoot independently from the two ends and include the measured join defect as another local error. Shifting the junction toward the outgoing and incoming offsets reduces the widths needed there. None of the search derivatives, trajectories, floating-point eigenvectors or reserves are assumed rigorous. Only the resulting rational data enter the interval tests.
