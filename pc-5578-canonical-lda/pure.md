# A uniform pure fallback estimate

For any $v\ge0$ on $\mathbb R^3$ with $\sqrt v\in H^1$ and mass $j\in\mathbb N$, there exists a normalized antisymmetric pure state at density exactly $v$, with
$$
 T\le C\left(\int|\nabla\sqrt v|^2+\int v^{5/3}\right),\qquad
 P\le D(v)+C\int v^{4/3}.
$$
All particles can have the same spin. The state lives on the support of $v$ in every coordinate. Constants do not depend on $j$. For zero particles use vacuum.

## 1. A dilute matrix with rank at most $Cj$

Let $R(x)$ be the first radius with mass $b$ in the ball about $x$, with $b>0$ a sufficiently small absolute constant. This is finite, positive and 1-Lipschitz by inclusion of balls. Take a maximal disjoint collection $B(x_i,R_i/20)$ with $R_i=R(x_i)$. The balls of radii $R_i/6$ cover by maximality and Lipschitz comparability. The balls of radii $R_i/4$ have bounded intersection degree by the same comparability and packing of the smaller balls. The system is locally finite. Normalize smooth bumps subordinate to this enlargement by their pointwise Euclidean norm, starting with bumps equal to one on the covering balls. This gives
$$
 \sum_i\chi_i^2=1,\quad \sum_i|\nabla\chi_i|^2\le C R(x)^{-2}.
$$
For $g_i=\chi_i\sqrt v$ we have $\|g_i\|^2\le b$ and
$$
 \sum_i\|\nabla g_i\|^2\le\int|\nabla\sqrt v|^2+C\int v^{5/3}
$$
by the square partition identity and $R^{-2}\le C_b(\mathcal M v)^{2/3}$, using Hölder and the Hardy–Littlewood maximal theorem at $5/3$.

Color the enlarged balls with a bounded number $J$ of colors so that like colors are disjoint. In each color group successive nonzero functions into bins until their squared norms sum to at least $b$, restarting after each completed bin. Include the possible infinite tail as a last bin. This yields at most $j/b+J$ bins. In each bin add the functions into a single $G_k$ with squared norm at most $2b$ and additive kinetic integral by disjointness. Then $\gamma=\sum |G_k\rangle\langle G_k|$ has density $v$, rank $d\le Cj$, and norm at most $2bJ\le 1/2$ by colorwise orthogonality. Here $J$ is geometric and independent of $b$. This avoids a bound on the volume of the support.

## 2. A short list with half occupations

In an orthonormal eigenbasis of $\gamma$ write its positive occupations as $p_i$. The pair energy of a determinant on $S$ is $\sum_{i<k\in S}V_{ik}$ with $V_{ik}\ge0$ the direct minus exchange integral of an orbital pair. Also
$$
 \sum_{i<k}p_i p_k V_{ik}\le D(v).
$$
This follows by subtracting the nonnegative exchange integral of $\gamma$. Move fractional coordinates in pairs preserving their sum, to random endpoints of the segment in $[0,1/2]^2$, retaining conditional means. One coordinate becomes an endpoint at each step and no lone interior entry can remain by the integer trace. The product of two distinct entries is a supermartingale (concavity along the two-coordinate move). The resulting patterns have $2j$ entries equal to $1/2$. By Carathéodory applied to occupations and the one scalar $\sum_{i<k}p_i p_k V_{ik}$, keep at most $d+2$ weighted patterns, preserving the mean vector and mean of that scalar.

## 3. Splitting without interference

For a pattern choose a uniformly random $j$-subset of its $2j$ orbitals, and also take its complement in the pattern, with equal weights. Occupations within the pattern are exactly $1/2$ regardless of the split. Each given pair has expected joint occupation $(j-1)/(2(2j-1))\le1/4$.

Choose the splits in sequence, rejecting either half differing from a previously used determinant by at most two substitutions. For a fixed previous determinant there are at most $\sum_{r=0}^2\binom jr\binom{d-j}r$ such $j$-sets in the entire universe. By a union bound the rejection probability is at most
$$
 \delta_j=4(d+2)\sum_{r=0}^2\binom jr\binom{d-j}r/\binom{2j}j .
$$
Since $d\le Cj$, for sufficiently large $j$ this is exponentially small. The two halves within a pattern differ by $j>2$ substitutions. By nonnegativity of pair energies the conditional expected cost of each split is at most its unconditioned bound divided by $1-\delta_j$. The weighted mean therefore admits a simultaneous choice with cost at most $D(v)/(1-\delta_j)$. The excess is bounded as required by Hardy–Littlewood–Sobolev and interpolation, $D(v)\le C j^{2/3}\int v^{4/3}$.

Superpose the determinants with the square roots of their weights. All off-diagonal one- and two-body matrix elements vanish by orthonormality in the untouched slots. This proves the claimed bounds, including the exact kinetic trace and density.

For the bounded number of exceptional small values of $j$, use the Harriman determinant with orbitals $\sqrt{v/j}\,\exp(2\pi i k F(x_1))$, $0\le k<j$, where $F$ is the cumulative first-coordinate distribution of $v/j$. The marginal $m=F'$ has $\|(\sqrt m)'\|_2^2\le j^{-1}\int|\nabla\sqrt v|^2$ by the Hilbert-space norm derivative. Hence $\|m\|_\infty^2\le 4j^{-1}\int|\nabla\sqrt v|^2$. The phase kinetic cost is at most $Cj^2\int|\nabla\sqrt v|^2$ and pair energy is at most direct. The finite threshold is absolute.
