# Two ways to obtain binding and the strict canonical sign

The potential representation in [proof.md](proof.md) applies to either example. Both use an ordinary sum of attractive Coulomb potentials at fixed, finite positions.

## A. Nine physical unit charges

Credit for the geometry, discrete mechanism and bound violation belongs to [G. Jiang and X. Liu, Hexagon 2612.01926v1, Eq. (1.4) and Theorem 1.1](https://hexagonmath.org/pdf/2612.01926v1). They give the stronger explicit threshold $L\ge100$. Here we only need existence at large finite $L$ and verify it below. Coordinates are given in tenths of the unit length, with third coordinate zero, before dilation by $L$.

$$
10R_i\in\{(\pm10,0),(\pm23,6),(0,8),(0,-14),(\pm23,15),(0,-25)\}.
$$

Include nuclear repulsion in $\mathcal E_M$ and denote by $C_k$ the minimum of the sum of inverse distances over unordered pairs in a $k$-subset of the undilated sites. Then, for $M=2,3,4$,
$$
\mathcal E_M=-M/2+C_{9-M}/L+o(L^{-1}). \tag{A}
$$

For the upper bound put hydrogen 1s orbitals cut off and renormalized within radius $r=L^{2/3}$ at distinct chosen sites. The kinetic and local attraction errors are exponentially small by the explicit orbital. Antisymmetrize including spin. Distinct supports remove exchange contributions. All intersite terms differ from the corresponding point terms by $O(r/L^2)$ by the mean value theorem. The net charge at each occupied site is zero. Minimize the cost of the remaining sites.

For the lower bound use a smooth quadratic partition of unity in each electron coordinate with a part at each nucleus supported within $2r$, equal to one through $r$, and a remaining exterior part at distance at least $r$ from all nuclei. Sine and cosine of a smooth radial transition on the disjoint annuli suffice. Product IMS costs $O(r^{-2})=o(L^{-1})$. Work on each assignment of labeled particles, ignoring symmetry in lower bounds.

* An exterior electron has kinetic energy at least zero and attraction bounded below by $-9/r$. All other electrons cost at least $-1/2-O(1/L)$ each in their nuclear neighborhoods, or $-9/r$ outside. Drop repulsions. This loses a fixed amount of binding and thus gives a strictly higher lower bound than (A) for large $L$.
* If two electrons are assigned to the same nucleus, their two on-site hydrogen operators plus mutual repulsion are bounded below by $-1+c$ with $c>0$ independent of $L$. Otherwise a normalized sequence at $-1$ would converge in distance to the product 1s spatial subspace by the hydrogen spectral gap. Even the bounded operator $\min(1,|x-y|^{-1})$ has a strictly positive scalar compression there, a contradiction. Drop the remaining repulsions and treat the other electrons as above. This branch also costs a fixed positive amount above the leading atomic minimum.
* With all electrons at distinct sites, keep all intersite terms, approximate them pointwise as in the upper bound, and use the hydrogen lower bound on each on-site operator.

Sum with the partition weights to obtain (A). Energies at $M=2,3$ differ by $-1/2+o(1)$ on adding the third electron. Thus $E(3)<E(2)$ for large $L$, and the HVZ theorem gives binding, since electrons may escape to infinity at zero cost and their mutual repulsion is nonnegative.

For clarity, [check.py](check.py) exhausts all $126+84+36$ subsets with exact integer bounds. If $d$ is squared distance in tenths coordinates, use $\lfloor\sqrt{100\cdot10^{28}/d}\rfloor$ and that integer plus one as bounds in units of $10^{-14}$. Taking minima gives
$$
\begin{array}{c|rr}
 k&10^{14}C_k\text{ lower}&10^{14}C_k\text{ upper}\\\hline
5&345294851137276&345294851137286\\
6&603249762623378&603249762623393\\
7&859665330423803&859665330423824
\end{array}
$$
Consequently $2C_6-C_5-C_7>0.015$. The canonical gap equals $(C_7+C_5-2C_6)/L+o(L^{-1})<0$ for large $L$. Fix any such finite scale for the comparison.

## B. Alternative using fractional charges

[Di Marino, Lewin and Nenna, Theorem 5 and the following remarks](https://arxiv.org/abs/2409.08632) give an example with $0=e_0>e_1>e_2=e_3>e_4$ and discuss adding distant weak charges. Use electronic energies here. Fix their large finite scale first. Add a nucleus of charge $z>0$ at distance $D$ from the origin, choosing $\delta=z^2/2$ so that
$$
2\delta<\min\{e_1-e_2,-e_2,e_2-e_4\}.
$$
Let $a_j$ be the isolated ion's electronic energies. We have $a_0=0$, $a_1=-\delta$, and $a_j\ge-j\delta$ by dropping repulsion.

As $D\to\infty$ the combined $M$-electron infimum tends to $\min_{0\le j\le M}(e_{M-j}+a_j)$. For the upper bound wedge compactly supported near-minimizers and then take the error to zero, even for unbound clusters. For the lower bound take a two-part smooth quadratic partition on each coordinate, localizing to within $D/2$ of the new nucleus or outside $D/3$ of it. IMS errors are $O(D^{-2})$, all neglected attractions are $O(D^{-1})$ and cross repulsions are nonnegative. Each assigned group retains antisymmetry within the group.

The minima for 2 and 3 are $e_2$ and $e_2-\delta$ respectively, by checking the finitely many splits. For 4 the limit is at most $e_4$. This gives strict binding of 3 and limiting gap at most $e_4-e_2+2\delta<0$. Both inequalities persist for large finite $D$. This second route uses no nine-site data.
