# The equilateral kick bound for any three harmonics

Denis Titov · Independent researcher · Physics Commons PC-90356

**Theorem.** Under the exact hypotheses of [PC-90356](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90356), write
$$
 U=12u=4-3|z|^2+\operatorname{Re}P(z),\qquad P(z)=\sum_{j\ge3}c_j z^j.
$$
If at most three coefficients are nonzero, with arbitrary complex phases and no upper bound on the degrees, then
$$
 \sum j^2|c_j|^2\le9,\qquad K(r)\le r^2/4\quad(0<r<1).
$$
Only a centered equilateral triangle gives equality. In particular this covers $3,6,9$, singled out in [#3381](https://github.com/DelicateNorman/pc-90356-contact/blob/937e02688e1c885ee3a3f15b5d3deb134f59c439/submission/proof.md). A violation of the general inequality would require at least **four** harmonics. This is a computer-assisted partial result. It makes no assertion for unrestricted spectra.

## 1. Two ways to exclude a ray

We use the following prior results with their original domain hypotheses. The proposed problem's [supporting note, §3](https://github.com/DelicateNorman/wake-kick-bound/blob/a7c8bcca2fb4b9cf0bb0ac77f6db3464d9d4033b/proof.md) places the closed unit disk in the interior of every nontriangle, places the cavity in the disk of radius two, and proves $|P(z)/z^3|<1$ inside. The contact lemma of #3381, §§2–3, states that for a nontriangle
$$
 F(z)=P'(z)/(3z^2),\quad |F(0)|<1,\qquad
 0<|z|\le1,\ |F(z)|=1\quad\Longrightarrow\quad
 H(z)=\operatorname{Re}(zP'-3P)>0. \tag{1}
$$
These are the comparison results used below. In particular, on a ray where $H\le0$ up to radius one, continuity from zero gives $|F|<1$ on the closed segment. The two-mode case is already covered by #3381, §4.

Suppose there are exactly three degrees $f<g<h$ with normalized squared sum $\sum j^2|c_j|^2/9\ge1$. We may assume equality. Indeed replace the potential by
$$
 u_s(z)=s^{-2}\left[u(sz)-(1-s^2)/3\right]
$$
on the appropriately rescaled positive level domain, $0<s<1$. These domains are convex by the square-root concavity used and proved in the supporting note, §5. The normalized center data and the equation are unchanged. The polynomial coefficients acquire factors $s^{j-2}$, so continuity gives equality for some $0<s\le1$. All three terms remain present and the result is still a nontriangle. The polynomial identity holds throughout by unique continuation and up to the boundary by continuity.

Write $(A,B,C)=(f|c_f|,g|c_g|,h|c_h|)/3$, so $A^2+B^2+C^2=1$. In direction $\theta$ write $X,Y,Z$ for the respective arguments of $c_j e^{ij\theta}$. The following conditions each give a contradiction.

**Contact test.** Let $X_j$ denote the three phases and $A_j$ the three amplitudes. Require every prefix sum in degree order of
$$
 (1-3/j) A_j\cos X_j
$$
to be nonpositive and require
$$
 AB\cos(Y-X)+AC\cos(Z-X)+BC\cos(Z-Y)\ge0. \tag{2}
$$
The prefix condition implies $H/3\le0$ along the radius by summation by parts against the decreasing weights $r^j$ for $0\le r\le1$. But (2) gives $|F(e^{i\theta})|^2\ge1$, contradicting (1).

**Radial test.** Require
$$
 A\cos X+(f/g)B\cos Y\,r^{g-f}+(f/h)C\cos Z\,r^{h-f}
 > V_f(r):=(f/3)(3r^2-4)r^{-f}\quad(1\le r\le2). \tag{3}
$$
Then $U>0$ on the entire segment, impossible since it meets the boundary. We test this on the polynomial, without assuming its PDE domain includes the entire segment. One sufficient condition for (3) is
$$
 \cos X_j>T_j=\max_{1\le r\le2}V_j(r)
 =\frac{8j}{3(j-2)}\left(\frac{3(j-2)}{4j}\right)^{j/2} \tag{4}
$$
for all three indices. Indeed each term in the original potential then contributes more than $A_j(3r^2-4)$ when the parenthesis is nonnegative, and $\sum A_j\ge1$. For negative parenthesis use positivity. The maximum occurs at $r^2=4j/(3(j-2))$. The thresholds decrease for real $j\ge3$: the log derivative is $\tfrac12\log(3(j-2)/(4j))+1/j<0$, using $\log(1-2/j)<-2/j$. At $j=3$ the threshold is one, so we use (4) only if $f\ge4$.

## 2. Phase sets and a transverse slice

For this section use **quarter turns** as units, modulo 4. Put $(f,g,h)=d v$, $v=(n,m,k)$ primitive, so phases trace a line $q+\mathbb R v$ modulo $4\mathbb Z^3$. In coordinates relative to $(2,2,2)$ consider the left polytope
$$
 \mathcal L=\operatorname{conv}([0,1]^3\cup[-1,0]^3).
$$
All coordinates have modulus at most one and pairwise differences at most one. Thus the phases in the original coordinates pass the contact test. When $f=3$, enlarge the hull with $(2,1,1)$ and $(-2,-1,-1)$, obtaining $\mathcal Z$. The last two coordinates still have modulus at most one and all differences still have modulus at most one. The first prefix term vanishes automatically, so this works too. For $f\ge4$, take also a **right** box about $(0,0,0)$ with half widths $w_j$ from [the certificate](certificate.md) satisfying $\cos(\pi w_j/2)>T_j$. This box passes (4).

Here is the covering argument. Choose a primitive integer relation $w=(a,b,c)$ with $w\cdot v=0$. For each of the centrally symmetric polytopes $P$ above, in its own centered coordinates take a section $w\cdot p=t$. Measure its transverse width by the range of $\lambda$ defined relative to any base point $p_0$ of that section by
$$
 v\times(p-p_0)=\lambda w.
$$
If the width is at least 4 at $t=T\ge0$, it is at least 4 throughout $[-T,T]$ by convexity and central symmetry. Thus every phase line whose centered $w$-coordinate modulo 4 lies in that interval meets the polytope. Indeed integer translations by multiples of 4 first put the line in the desired plane by primitivity of $w$. Within the plane there is a translation by $4u$ with $v\times u=w$: take $u=w\times b_0$ for integral $b_0$ with $v\cdot b_0=1$. The available transverse positions therefore meet any closed interval of length 4. Equal positions mean the difference is parallel to $v$.

Width at $T=2$ suffices by itself. If $a+b+c$ is odd the left and right centers project two units apart modulo 4, so left coverage to $T$ and right coverage to $2-T$ suffice together.

## 3. All primitive top frequencies from 144 on

Put $s=\lfloor\sqrt{k}\rfloor$. Among $(s+1)^2>k$ pairs in $\{0,\ldots,s\}^2$ two have equal $an+bm$ modulo $k$. Subtract and divide the resulting triple by its gcd. This gives $w$ with $0<r_0=\max(|a|,|b|)\le s$. The central section of $\mathcal L$ contains the segment in direction $(-b,a,0)$ obtained with multipliers between $\pm1/(2r_0)$, since $[-1/2,1/2]^3\subset\mathcal L$. Its width is $k/r_0$. If the support value $H_P=\max_{p\in P}w\cdot p$ is at least 3, convex combinations with a maximizer give width at least $(1-2/H_P)k/r_0\ge4$ at level 2 for $k\ge144$. Use $P=\mathcal L$ or $\mathcal Z$ as applicable.

The support for $\mathcal L$ is the larger of the positive and negative coefficient sums in absolute value. It cannot be one, since the frequencies are positive and distinct. The relations with support two, up to overall sign, express
$$
 m=2n,\quad k=2n,\quad k=2m,\quad k=n+m,\quad 2m=n+k .
$$
Indeed each side has either one or two summands. Two summands on both sides can only give the last relation after cancellation and ordering.

* For $f=3$, the first two relations have support at least three on $\mathcal Z$ by the added vertices. For $k=2m$ take $w=(0,-2,1)$ and the segment from $(0,-1,0)$ to $(-1,-1,0)$ at level 2. For $k=n+m$ take $w=(-1,-1,1)$ and the segment from $(-1,-1,0)$ to $(-2,-1,-1)$. Each has width $m\ge4$.
* For $f\ge4$ the first four relations have odd coefficient sum and $r_0\le2$. At level 1 the left width is at least $k/(2r_0)$. The right box contains $[-0.45,0.45]^3$, of support $1.35$ for these relations. Its width at level 1 is at least $0.9(1-1/1.35)k/r_0>4$.
* For either leading degree in the final relation, $w=(1,-2,1)$ has the level-2 segment from $(0,-1,0)$ to $(1,0,1)$ of width $m-n$. If $m-n<4$, then $n=k-2(m-n)\ge138$. All right half widths are then at least $0.75$. The cube of this half width has support 3 and central width at least $1.5k/r_0$, enough again.

## 4. The finite remainder

For $k<144$ the [integer verifier](check.py) first uses the same slices, with the actual polytopes. For a primitive triple the general tests need only its smallest multiplier with $dn\ge4$, because the right widths are nondecreasing. The case $dn=3$ is checked separately. A direct two-angle cover handles the $1:2:3$ ratio from multiplier six. This leaves 21 actual degree triples. They are checked using (2) with its prefix condition or the full (3), in closed boxes for two angles and two amplitude parameters. [The certificate](certificate.md) proves the enclosures and describes every split. The branch results are recorded in [checks.txt](checks.txt).

This eliminates every normalized triple and proves strictness of the coefficient bound for three actual terms. For $0<r<1$, Parseval gives
$$
 16K(r)^2/r^4=\tfrac19\sum_{j\ge3} j^2|c_j|^2 r^{2j-6}.
$$
Together with the lower-mode theorem and triangle example of #3381 this proves the claim.
