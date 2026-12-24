# The enlarged set of transported derivatives

Use the notation and the probability input of [the main proof](proof.md). This extends the transported derivatives of [#4309](https://github.com/OpenRSI-Foundation/physics-commons/issues/4309) and [Yu #4702, §5](https://github.com/hmyuuu/OP/blob/8bdff4f10e22a063d820ef467ec957f3a7aea78a/problems/PC-141-YM-C10/proof.md). All geometries below can be read in the infinite grid, since the fixed neighborhood embeds for all sufficiently large sides, even or odd.

## A. Local integration by parts

Use a Hermitian basis $H_a$ orthonormal for ordinary trace, so $\sum_a H_a M H_a=\operatorname{Tr}(M)I$. Orient a selected edge $i$ as desired and let $F_i$ be a path from the base to its tail using only unselected or earlier edges. Use the same symbol for the transporter. Write $D_i^a$ for the variation

$$
 U_i\longmapsto F_i^* e^{isH_a} F_i U_i.
$$

This field has zero Haar divergence. Define the Hermitian force by $\operatorname{Tr}(H_a V_i)=-D_i^a\mathcal A$. For a bounded Hermitian matrix word test $J$ use

$$
 R_i(J)=\beta\operatorname{tr}(V_i J)-N^{-2}\sum_a D_i^a\operatorname{Tr}(H_a J).
$$

Its expectation is zero. For the fixed tests here, $\mathbb E R_i(J)^2=O(N^{-2})$ by applying the same identity to $J R_i(J)$. Indeed the remaining derivative is $N^{-2}$ times the derivative of $R_i(J)$ with frozen generator $J$. Completeness expresses $R_i(J)$ as a fixed sum of products of normalized traces with bounded coefficients. Differentiating such products costs at most a constant since the words have bounded length and the inserted generators have bounded operator norm. This suffices for convergence in probability for the entire finite list.

Apply this to $J=V_i$ with derivative index $j\ge i$. Then in the limit $\beta\operatorname{tr}(V_i V_j)$ equals $-N^{-2}\sum_a D_j^a D_i^a\mathcal A$ up to an error tending to zero in probability. The later derivative never hits the earlier frame. The diagonal is the sum of six incident real normalized traces. On a common face two distinct insertions give the real part of a product of two normalized traces, with the product sign of the two circulations. Indeed after transporting the generators the word is cyclically $\operatorname{Tr}(H_a U H_a W)$, multiplied by the two signed factors of $i=\sqrt{-1}$. Here $U,W$ are the two arcs closed by the frames at the insertion points. A reverse traversal places the insertion after the reversed edge. When one closed arc cancels, the factor is just the signed real normalized face trace. In all cases the absolute value is at most one.

## B. Geometry

Take the central cycle $(1,2,-1,-2)$ in signed coordinate directions. For each edge $e$ let $p$ be its central prefix and $o$ the preceding signed direction, cyclically. Its exterior detour is $(o,e,-o)$. An entry below gives the selected direction and the entire frame from the central base. Write $s$ for any of $\pm3,\pm4$. Use the rows in this order with central edges taken in their cycle order and detour edges in path order.

|Group|Edges|Direction|Frame|Weight per edge|
|---|---:|---|---|---:|
|C|4|$e$|$p$|$1/4$|
|D|12|detour step $d$|$p$ then detour prefix $a_d$|$a=0.029$|
|T|16|$e$|$p,s$|$t=0.027$|
|K|48|$d$|$p,a_d,s$|$k=0.0054$|
|R|16|$e$|$p,s,s$|$r_2=0.0029$|
|Q|16|$e$|$p,s_3,s_4$ with $s_i=\pm i$|$w=0.0052$|

The transverse steps in frames are unselected. Let $V$ be the indicated weighted sum of forces. The following counts are for unordered pairs. [stencil.py](stencil.py) independently enumerates the incidences and checks the frame order and a tiling of each relevant arc by unit faces.

The central face has all four C edges. On its four coplanar exterior faces the combined coefficient for the C diagonal and its mixed terms is $1/16-3a/2$ per face. On the sixteen transverse faces it is $1/16-t/2$. Both are positive. On each of these faces all C mixed terms have opposite circulation and one trivial arc. Hence the upper bound $m$ applies to each combined term. In D there are twelve pairs within the individual detours with one trivial arc and four additional pairs at corners. In T there are six pairs in each of four squares. The resulting contribution, including diagonals, is at most

$$
 G_0=(9/4-6a-8t)m+(96m+8)a^2+(96m+48)t^2 .
$$

There are four translated copies of D in K, with 64 pairs in total. R and Q have four squares each, with 24 pairs per group. For their off-diagonal terms within each group use absolute value one.

The remaining mixed pairs all have opposite circulation. The two numbers in a column header below bound the number of elementary faces needed for each closed arc, allowing transported faces. In particular a zero gives a trivial arc.

|Pairs|$(0,1)$|$(1,2)$|$(2,3)$|
|---|---:|---:|---:|
|D,K|48|0|0|
|T,K|16|16|16|
|T,R|16|0|0|
|T,Q|16|16|0|

To see exhaustiveness, within each single transverse displacement the only new coplanar interactions with T are its own exterior detours. Across distinct parallel planes a common face requires identical projected edges and unit transverse separation. For D,K and T,R the displacement is appended to the original frame. For T,Q either the displacement is appended or its order differs by one square. For the $j$th detour step in T,K move the transverse step past $j-1$ steps of the detour. The first arc thus costs at most $j-1$ faces, the other at most one additional face. Each interchange inserts one conjugated unit face, as is also checked by the finite word test.

Put $\delta=1-l$. For a product of $j$ transported faces the real normalized trace is at least $1-j^2\delta$ in the limit by the triangle inequality in normalized Hilbert–Schmidt norm applied to its difference from the identity. A single face has vanishing imaginary normalized trace in the limit. For two factors the imaginary part has magnitude at most $2\delta$ by expanding about the identity and using Cauchy–Schwarz on the product of the two differences. The three columns therefore have **unsigned** real product lower bounds

$$
 l,\qquad l(1-4\delta)>0.755,\qquad
 (1-4\delta)(1-9\delta)-2\delta>0.32 .
$$

The sign then makes these upper estimates for the mixed terms after negation. In any subsequential limiting law of the finite list, almost surely

$$
\begin{aligned}
 \beta\operatorname{tr} V^2
 &\le G_0+(288m+128)k^2+(96m+48)(r_2^2+w^2)\\
 &\quad-2[48kal+16kt(l+0.755+0.32)+16r_2tl+16wt(l+0.755)]\\
 &<1.987 .
\end{aligned}
$$

## C. Two tests

Only central edges differentiate the chosen central $P$, always by a left insertion. The tests $S$ and $SC=\operatorname{Im}(P^2)/2$ give, in the same limiting notation,

$$
 \beta\operatorname{tr}(VS)=x,\qquad
 \beta\operatorname{tr}(VSC)=(1-2f_x+x^2)/2.
$$

The second divergence is half the sum of the real parts of $\operatorname{tr}P^2$ and $(\operatorname{tr}P)^2$ by completeness, with $y\to0$. Subtract $x$ times the first identity to get $v-h/2$ for the centered test. This is a linear combination of identities after differentiation.

Take $p_0=0.235$ and $J_0(x)=x+p_0h/2$. Since $C$ and $S$ commute,

$$
 \operatorname{tr} S^2(C-xI)=-\operatorname{tr}(C+xI)(C-xI)^2\ge-2v,
 \qquad \operatorname{tr}S^2(C-xI)^2\le0.47v .
$$

Pair $\beta V$ with $S(1-p_0(C-xI))$ and use $B=19.87$. Cauchy–Schwarz gives

$$
 (J_0(x)-p_0v)^2\le B[h-(1-4p_0-0.47p_0^2)v] .
$$

As $J_0(x)\le1$ and $B(1-4p_0-0.47p_0^2)>2p_0$, this requires $J_0(x)^2\le Bh$. The left side increases on $[l,1]$ while the right side decreases. It fails already at $x=0.9755$. This gives the input for the mean calculation in [proof.md](proof.md).
