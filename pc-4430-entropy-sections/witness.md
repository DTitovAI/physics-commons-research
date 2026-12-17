# A scalar input via a binary lift on a translated shell

This is a derivation of (3) of the [main note](proof.md). The orders and constants are those of [G. Mergen, Theorem 1, draft of December 16, 2026](https://www.gokhanmergen.com/agentic-information-theory/papers/entropy-region-double-markov-ingleton.pdf). I use his asymmetric packed-center idea. I replace the Vandermonde construction by the variable-degree version of the binary flip from [L. Csirmaz, §5](https://arxiv.org/abs/2612.21228) and use averaging over a lattice translate to count good pairs. The section and the facet alternative are separate from this scalar estimate.

## Upper bound

For each positive integer $k$, [DFZ, Theorem 10](https://arxiv.org/abs/1104.3602) in the indexing of [Csirmaz, Theorem 2](https://arxiv.org/abs/2612.21228) gives
$$
 (2^k-1)X\le D_1+k2^{k-1}(D_2+D_3)
 +(k2^{k-1}-2^k+1)(D_5+D_6)
 \le H+k2^{k-1}P_0.
$$
Here $H=H(ABCD)$. At $H=1$, $P_0\le t$ take $k=\lceil\log(1/t)\rceil$ to obtain the upper bound in (3). At zero defect send $k$ to infinity.

## Binary lift

Suppose $(J,K',Z)$ is a finite tripartite law. Each pair determines the third variable. Whenever all three pairs of a triple occur in the support, that triple occurs. Assume $H(J)=H(K')=r$. Write $a=H(Z)$, $e=H(J,K',Z)$, $p=r+a-e$, $m=|\operatorname{supp}Z|$. Let $W$ be an independent uniform word of $m$ bits indexed by the possible colors $Z$. Set

* $A=W$, $B=W\oplus{\bf1}_Z$, flipping just the chosen bit.
* $C$ records $J$ and the bits of $W$ at colors absent from the neighborhood of $J$.
* $D$ records $K'$ and the bits at colors absent from the neighborhood of $K'$.

Let $u,w$ be the mean neighborhood sizes of $J,K'$ respectively. Given a supported endpoint pair, their color neighborhoods intersect in exactly the chosen color, by the two support conditions. Thus $CD$ records both endpoints and all bits except the flipped one. The word $B$ is also uniform independent of the triple, and the bits recorded by $C,D$ agree for $A,B$. It follows that

$$
\begin{aligned}
H(A)=H(B)&=m,& H(AB)&=m+a,\\
H(C)&=r+m-u,& H(D)&=r+m-w,\\
H(AC)=H(BC)=H(AD)=H(BD)&=m+r,& H(CD)&=e+m-1 .
\end{aligned}
$$
All triples and the full entropy equal $m+e$, by pairwise determination. In particular every $D_i$ for $i\in E$ equals $p$. We get
$$
P_0=4p,\qquad X=2a-r-3p-1,\qquad H=m+e.
$$
Indeed $I(A;B\mid C)=u-a+p$, $I(A;B\mid D)=w-a+p$ and $I(C;D)=2r-e+m-u-w+1$. Degree terms cancel. Neither regularity nor uniformity of the colors is assumed.

## Packed centers and a single translate

Let $d$ tend to infinity, put $R=d^2$ and write $V$ for the volume of the Euclidean $d$-ball of radius $R$. Greedily pack centers $\mathcal Z$ from $\{1,\ldots,d\}^d$ at mutual distances greater than $\sqrt d$. A ball of radius $\sqrt d$ about a center contains at most $C^d$ lattice points for an absolute $C$, by enclosing disjoint unit cubes in the ball of radius $3\sqrt d/2$ and using the unit-ball volume formula. Thus
$$
 d\log d-O(d)\le\log M\le d\log d,\quad M=|\mathcal Z|.
$$

Use the shell $R^2-d<\|u\|^2\le R^2$. Its volume is
$$
 V[1-(1-d^{-3})^{d/2}]\sim V/(2d^2).
$$
For each center $z$, retain the part where $|u\cdot z|\le2d^3$. Isotropy gives mean square at most $R^2\|z\|^2/d\le d^6$ on the shell, so at least $3/4$ of its volume remains.

For a shift $\tau$ uniform on $[0,1)^d$, the expected number of points of $\mathbb Z^d+\tau$ in a bounded measurable set equals its volume by tiling. Sum this expectation over centers. Choose one shift with at least $c_0 M V/d^2$ good pairs $(z,u)$, with $c_0>0$ absolute. Take the union with their reflections $(z,-u)$ and use the uniform law on this finite union. Set
$$
 Z=z,\qquad J=z+u,\qquad K'=z-u .
$$
All labels are finite-valued even if the shift is real. Reflection gives endpoint symmetry. Any two determine the third. If the supported endpoints of $(z,u)$ are both incident to a center $z'$, then
$$
 \|z-z'\|^2+\|u\|^2=(\|J-z'\|^2+\|K'-z'\|^2)/2\le R^2.
$$
Thus $\|z-z'\|^2<d$ and $z'=z$. This proves the support conditions.

Every endpoint has squared norm at most $R^2+5d^3$ and is in one of two translates. Its support size is at most twice the volume of the ball of radius $\sqrt{R^2+5d^3}+\sqrt d/2$, by unit cubes. This is $O(V)$ since the radius ratio is $1+O(1/d)$. For fixed center the number of possible $u$ is likewise $O(V)$. Hence
$$
\begin{aligned}
 e&\ge \log M+\log V-2\log d-O(1),\\
 r&\le\log V+O(1),\qquad \log M-2\log d-O(1)\le a\le\log M,\\
 p&\le2\log d+O(1).
\end{aligned}
$$
Here the lower bound on $a$ follows by subtracting $H(u\mid Z)$ from $e$. The ball volume formula and Stirling give $\log V=\tfrac32 d\log d+O(d)$. The bit construction therefore has
$$
 X\ge\tfrac12 d\log d-O(d),\quad P_0\le8\log d+O(1),\quad H\le d^d+O(d\log d).
$$

For any sufficiently small $t>0$, put $L=\log(1/t)$ and $d=\lfloor L/\log L\rfloor$. Multiply the profile by $t/(8\log d+C_1)$ for a fixed sufficiently large positive $C_1$. Its total entropy tends to zero since $d\log d\le L-L\log\log L/\log L$. Add a nonnegative multiple of $r_1$ to reach $H=1$ at fixed $P_0,X$. This gives $P_0\le t$ and $X\ge(1/16-o(1))tL/\log L$, proving the other half of (3).

## A finite nonzero point in the actual plane

For $s_i=1$ one has $g(10^{-6})>3\cdot10^{-9}$. Here is an independent finite illustration, using the cyclic-style midpoint construction of Csirmaz on an elementary abelian group.

Let $U$ be the nonzero solutions to $x_1^2+x_2^2+x_3^2=x_4^2$ over $\mathbb F_3$. There are twenty. For all 400 ordered pairs $u,v\in U$, the midpoint $-u-v$ lies in $U$ precisely for $u=v$, as verified by `stress.py`. This property persists in the Cartesian fourth power. In $G=(\mathbb F_3^4)^4$ take independent uniform $Z$ on $G$ and $S'$ on $U^4$, with $J=Z+S'$ and $K'=Z-S'$. The two color neighborhoods of a supported pair have only the actual color in common by the midpoint property. Any pair determines the triple.

Write $m=81^4$, $b=20^4$. The binary lift gives $X=\log(b^3/(2m^2))>7/50$, $P_0=4\log(m/b)<44$ and $H=m+\log(mb)<44000000$. These strict comparisons use only integer powers. Divide by $44000000$, then fill each free coordinate to one and each charged coordinate to $10^{-6}/4$ using (B). This proves the stated positive lower bound without allocating a table with $2^m$ words.
