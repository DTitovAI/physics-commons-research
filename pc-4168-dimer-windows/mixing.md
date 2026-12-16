# Counting paths through a moving cut

This supplement uses the three finite conditions in [the proof](proof.md) and, for sections of even area, one additional check from the same table. Fix the section and the width $w$. Set $Z$ equal to the number of closed tilings of length $N$. The case $Z=1$ needs no estimate. For any attainable exit at any height of the same parity as $w$ fix one prefix of length $w$ ending there. Call it a cap. Such a cap exists by shortening or padding. Reversing the order of the layers gives a path of floors from this exit to the empty exit. Empty cuts have no crossing edges.

For an ordered pair of full tilings $A,B$, write $A_i,B_i$ for their exits after $i$ floors. At a cut $j\equiv w\pmod 2$ with $0\le j\le N-2w$, use an intermediate tiling of length $N$ in the following order.

1. the first $j$ floors of $B$,
2. the reversed cap from $B_j$ to empty,
3. the cap from empty to $A_{j+2w}$,
4. the remaining suffix of $A$.

Both caps exist by considering prefixes, including for odd-area sections. Crossing edges are specified by the coincident exits. Start at $j=0$ or $1$ according to parity. Reach this first intermediate tiling from $A$ by changing only the first $2w+j$ floors. They have fixed exit. If $j=1$ then $w$ is odd and $2w+1$ has the required parity. Thus the arbitrary-exit assertion applies in both cases.

Advance $j$ by two whenever possible. First treat the right cap and the next two floors of $A$, a prefix of length $w+2$ from an empty cut, ending at $A_{j+2w+2}$. Replace them by a pair of vertically filled floors followed by the new cap. Now treat the left cap with this pair, leaving its right cut empty. In reverse order it is a prefix of length $w+2$ ending at $B_j$. Replace it by the next two floors of $B$ followed by the new reversed cap in forward order. This gives exactly the next intermediate tiling. Both paths exist by the same-parity assertion.

At the final cut $j$ there are $2w$ or $2w+1$ floors left to change to $B$. The left exit $B_j$ may be nonempty. When the remaining length has parity $w$, reverse and use the arbitrary-exit assertion. For odd $N$ the remaining length has the other parity. The next argument checks this endpoint separately.

## Endpoint condition

For an odd length $N$ of even volume the section is balanced. In the table these are precisely $3\times4,4\times4,3\times6,4\times5$. In each, at depths $w-1$ and $w$ all colour-balanced exits occur and have a single class. Indeed the count is $\binom{|D|}{|D|/2}$ at each of those two depths, and the maxima are one, as recorded in [windows.txt](windows.txt). The count follows from choosing equally many vertices of both colours. Necessity follows by counting colours in the tiled prefix. The formula for the number of such subsets follows from Vandermonde's identity. Hence every exit of height $w+1$ can be shortened to height $w-1$ by the window move, and any two fillings of the latter height are connected. Induction using the same window now proves connectivity at every height at least $w-1$ with arbitrary common exit for these sections. Thus the final suffix can always be changed by reversing it. For odd area the total length is even and the original parity argument already applies. If no cut fits, use any path in the bounded length closed box.

## Congestion

Choose paths deterministically, taking simple paths within the bounded windows. There are $O_D(N)$ stages and each stage uses a bounded number of edges. For a fixed stage with a change in the interval $(j,j+2w+2]$, each intermediate state keeps the prefix of $B$ before the interval and the suffix of $A$ after it. The crossing masks at these two cuts are unchanged. Encode the missing prefix of $A$ and suffix of $B$ by a second closed tiling with those outside pieces and with the interval filled by a reversed cap, a vertical pair, and a forward cap. The required two masks are attainable at the indicated prefix heights of parity $w$. The two original interiors in the interval have only a bounded number of possibilities. Thus for fixed stage and fixed traversed edge there are at most $O_D(Z)$ choices of the ordered pair, including a bounded factor for repeated traversal. At the initial stage the suffix of $A$ is fixed, leaving boundedly many choices of $A$ and at most $Z$ choices of $B$. The last stage uses the reversed count. This bounds the total traversals of any edge by $O_D(NZ)$.

For a function on the tilings, write variance under the uniform law as $(2Z^2)^{-1}\sum_{A,B}|f(A)-f(B)|^2$. Telescope along these paths and use Cauchy–Schwarz with maximum path length $O_D(N)$. We obtain

$$
 \operatorname{Var}(f)\le \frac{C_D N^2}{Z}
 \sum_{\{u,v\}\ {\rm move}} |f(u)-f(v)|^2.
$$

The sum divided by $Z$ is the Dirichlet form at unit rate per undirected move. Extra allowed moves of the same rates can only improve the bound. This proves the relaxation estimate. The standard finite symmetric semigroup estimate, obtained by applying the spectral gap to the centered density of a point mass, bounds total variation by $\sqrt Z e^{-t/(C_D N^2)}/2$. As $\log Z=O_D(N)$, fixed-accuracy mixing takes $O_D(N^3)$ continuous time.
