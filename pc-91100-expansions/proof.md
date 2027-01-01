# The cost of arbitrary outward expansions of a skew Fermi pattern

**Denis Titov · PC-91100**

## Result and comparison

Use turns on the unit circle. For half-filled unions $E$ of at most $R$ arcs set
$$
 I(E)=\sum_{n\ne0}|\widehat{1_E}(n)|^4,\qquad I_R=\min_E I(E),\qquad
 L_R=R^2(2a^3/3-a^4),\qquad a=(1-\sqrt{1-1/R})/2 .
$$
The answer to [PC-91100](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91100) is **no**. The scaled lower limit is zero. This answer is due to [Soga, #10303](https://github.com/OpenRSI-Foundation/physics-commons/issues/10303). The main result here concerns the scope and optimality of the construction.

Let $p=4R-1$, $b=1/p$ and use cyclic indices modulo $p$. Start with cells of width $b$ centered at $j/p$, with occupation bits $c_j$ satisfying
$$
 c_j+c_{-j}=1-1_{j=0},\qquad
 \sum_j c_j c_{j+m}=R-1+R1_{m=0}. \tag{1}
$$
For each jump $s_j=c_j-c_{j-1}\ne0$ move the edge $x_j=(j-1/2)b$ outward by $d_j\ge0$, thus to $x_j-s_jd_j$. Set $d_j=0$ at other sites and require $\sum d_j=\mu=b/2$. No gap closes. There are $2R$ jumps by (1), so this gives a half-filled set of $R$ arcs.

**Theorem.** Uniformly over these patterns and all such displacements, for large $p$,
$$
 \Delta(E):=I(E)-L_R \ \gtrsim\ p^{-10/3}+ R\sum_j d_j^3 . \tag{2}
$$
The minimum of $\Delta(E)$ in this family has order $p^{-10/3}$ even if expansion into any gap initially one cell wide is **forbidden**. Constants are absolute. This does not determine the optimum over unrestricted seas.

[Zhang and Cui, #9668](https://github.com/OpenRSI-Foundation/physics-commons/issues/9668) gave the [overlap lower bound and reflected construction](https://github.com/DelicateNorman/fermion-pauli-hole/blob/754b1b11a376a433c25b223e024e9a99a6256980/proof.tex). [Soga's proof](https://github.com/gawakkyu0603-bit/physics/blob/4ca245a0a4223bebaa8e594e57bbfd2980bad025/OpenRSI-Physics/physics-commons-pc91100/solution.md) attained order $p^{-10/3}$ by sparse expansion and proved a matching bound on those examples. [Kuang, #12205](https://github.com/OpenRSI-Foundation/physics-commons/issues/12205) proved a universal lower bound of order $R^{-5}$ and a [sharp lower bound](https://github.com/fykuang02/open-problem/blob/307224be32682a7b0a8bcf2786796c469beb978c/problems/PC-91100/README.md) for arbitrary initial cell patterns under a positive-fraction hypothesis on one-cell gaps. Our lower bound uses (1) in exchange for removing that hypothesis. The new steps are the sign estimate, elimination of an unknown cross term in two passes, and the supply of pairs avoiding every one-cell gap. We include the construction and estimates to give a complete proof.

## 1. Overlaps

Write $C(g,f)(t)=\int g(x)f(x+t)\,dx$, $f=1_E$, $F=C(f,f)-1/4$ and $F_*=R(a-|t|)_+-Ra^2$, with circular distance to zero. Both functions have zero mean. By Parseval and direct integration their squared norms are $I(E)$ and $L_R$. For any admissible sea the loss by translation is at most $R|t|$. Since $Ra(1-a)=1/4$ this yields
$$
 \Delta(E)=\|F-F_*\|_2^2+
 2R\int_{|t|\le a}(a-|t|)(F-F_*)(t)\,dt\ \ge\ \|F-F_*\|_2^2. \tag{3}
$$
Write $f^0$ for the initial indicator, $\nu=(1-b)/2$, $g=f-f^0\ge0$. By linear interpolation of (1) the centered overlap of $f^0$ is
$F^0=R(b-|t|)_+-Rb^2$. Since $R(a-b)(1-a-b)=1/(4p^2)$, we have $a-b=O(p^{-3})$ and $\|F^0-F_*\|_\infty=O(p^{-2})$.

## 2. A signed discrete estimate

All discrete norms below use counting measure. For any $v_j=s_j l_j$, $l_j\ge0$, put
$$
 A_m=\tfrac12\sum_j v_j(s_{j+m}+s_{j-m}),\qquad A_-=\max(-A,0).
$$
We claim for $R\ge25$ that
$$
 \|A\|_2\ge \tfrac12\sqrt R\|v\|_2,\qquad
 \|A_-\|_2\ge \tfrac1{36}\sqrt R\|v\|_2 . \tag{4}
$$

Indeed let $D(v,w)_m=\sum_jv_j w_{j+m}$, $Jv_j=v_{1-j}$ and $v^+=(v+Jv)/2$. Equation (1) gives
$$
 \|D(v,s)\|_2^2=R\sum_j(v_j-v_{j+1})^2,\qquad
 Js=s+\delta_0-\delta_1 .
$$
The first identity follows by differencing the correlation of the bits twice. As $D(Jv,Js)_m=D(v,s)_{-m}$, replacing $A$ by $D(v^+,s)$ costs at most $\|v\|_2$ in norm. The signs of $v$ and $Jv$ agree where both are nonzero, as just one of $s_0,s_1$ is nonzero. Thus $\|v^+\|_2^2\ge\|v\|_2^2/2$. Only the bond $(0,1)$ can have a positive product of neighboring entries of $v^+$. In fact consecutive nonzero jumps alternate in sign, and reflection only fills the missing sign at 0 or 1 by copying its neighbor there. More explicitly $c_1+c_{-1}=1$ and $c_0=0$, so the signs at $-1,2$, when present, oppose the common sign at $0,1$. Therefore
$\sum v_j^+v_{j+1}^+\le ((v_0^+)^2+(v_1^+)^2)/2$ and the squared difference norm is at least $\|v^+\|_2^2$. This proves the first bound using $\sqrt{R/2}-1\ge\sqrt R/2$.

For the second take the average $M_K$ of $K=64$ successive translates in $m$. The moving sum of the $s$ kernel telescopes to a difference of two translates of $c$. In $D(v,c)$ the constant part of $v$ disappears under that difference, and (1) gives norm $\sqrt R\|v-\overline v\|_2$ for the mean-free correlation. Hence
$\|M_K A\|_2\le2\sqrt R\|v\|_2/K$.
For $A_+=\max(A,0)$ all cross terms in the squared norm of its moving sum are nonnegative. Thus
$$
 \|A\|_2\le\sqrt K\|M_K A\|_2+(\sqrt K+1)\|A_-\|_2 .
$$
This proves (4). The sign matters because the self-overlap of the added strips can be large.

## 3. Two passes over the offsets

For $0\le u\le b/2$ sample a function $H$ by
$\mathcal S H(m,u)=(H(mb+u)+H(mb-u))/2$. The squared norm over $m,u$ (sum and integral) is at most $\|H\|_2^2/2$ by Jensen. With $t_j=(c_{j-1}+c_j)/2$ define
$$
 B_m=\sum_j d_j(t_{j+m}+t_{j-m})-2\nu\mu-\mu^2,\qquad
 v_j(u)=s_j(d_j-u)_+ .
$$
Using $A(u)$ from (4) and $U=\mathcal S C(g,g)$ gives the exact equation
$$
 \mathcal S(F-F_*)=B-A(u)+U+\mathcal S(F^0-F_*) . \tag{5}
$$
To verify it, sample $C(g,f^0)$ on one strip. Its two shifts see different sides of the target jump for distances below $u$ from the strip base and the same side above $u$. The contribution is $d_jt_{j+m}-s_j s_{j+m}(d_j-u)_+/2$. No other jump intervenes since $u+d_j\le b$. Reversing $m$ accounts for $C(f^0,g)$. Endpoint values have measure zero.

First, $U\ge0$ and $\|U\|_2^2\le\mu^3/2$, using the supremum $\mu$ and integral $\mu^2$ before sampling. From (3) and (5),
$\|B-A\|_2^2\lesssim\Delta+p^{-3}$.
Subtract the values at $u$ and $u+b/4$ for $0\le u\le b/4$. This removes $B$, and (4) applies to the difference because the new weights are $\min((d_j-u)_+,b/4)$. For each $j$ their squared integral is at least $d_j^3/8$ by restricting to $u\le d_j/2$. Thus
$$
 R\sum d_j^3\lesssim \Delta+p^{-3}. \tag{6}
$$
If $\max d_j\ge b/8$, the left side is at least a constant times $p^{-2}$, so for large $p$ the error is absorbed.

Otherwise, on $b/4\le u\le b/2$ both $A$ and $U$ vanish, since the difference of two strip offsets has magnitude less than $b/4$. This controls the constant-in-$u$ term on the full interval by $\|B\|_2^2\lesssim\Delta+p^{-4}$ via (5). Now $\|U-A\|_2^2\lesssim\Delta+p^{-4}$. Pointwise $|U-A|\ge A_-$, so the second inequality in (4), integrated in $u$, gives in both cases
$$
 R\sum d_j^3\lesssim \Delta+p^{-4}. \tag{7}
$$
In particular we never assume that the self-overlap of arbitrary strips has small additive energy.

## 4. The grid frequencies

Take $H=p^{-5/3}$. If strips longer than $H$ carry at least $\mu/4$, then $R\sum d_j^3\ge R H^2\mu/4\gtrsim p^{-10/3}$. Otherwise, for $1\le k\le1/(6pH)$, all base points have the same phase $(-1)^k$ at frequency $kp$. The short strips have cosine in that direction at least $1/2$, and the long ones cost at most $\mu/4$. Hence $|\widehat f(kp)|=|\widehat g(kp)|\ge\mu/8$. The tent coefficient is
$$
 R\sin^2(\pi kp a)/(\pi kp)^2\le R(a-b)^2=O(p^{-5}).
$$
Parseval in (3) gives $\Delta\gtrsim p^{2/3}p^{-4}$. In either case (7) now gives (2).

## 5. Sharpness with the narrow gaps left untouched

We first supply many admissible pairs. Write $b_i'=2c_i-1$ and $z_i=b_i'b_{i+1}'b_{i+2}'b_{i+3}'$. At each nonzero lag the sign autocorrelation is $-1$ by (1). Since $z_i z_{i+1}=b_i'b_{i+4}'$, the cyclic list of $z_i$ has $(p+1)/2$ sign changes. Thus at least $(p+1)/4$ entries are positive. The count of the windows 0011 and 1100 is
$$
 \tfrac18\sum_i(1+b_i'b_{i+1}')(1-b_{i+1}'b_{i+2}')(1+b_{i+2}'b_{i+3}')
 =\tfrac18(p+2+\sum_i z_i)\gtrsim p.
$$
Their middle edges meet a run and a gap both of length at least two cells. Excluding windows meeting cell zero and the fixed edge of $J$, reflection and complementation preserve this condition and pair the remaining edges with identical jump signs.

Choose $k=\lfloor p^{2/3}\rfloor$ of these pairs with edge set $S$ and counts $r_m=\#\{(i,j)\in S^2:j-i=m\}$ such that
$\sum r_m^2\lesssim k^2+k^4/p$. Here is the sampling argument of the sparse construction. Among $M\asymp p$ available pairs, a quadruple of equal differences using $d$ distinct pairs survives a uniform sample with probability at most $(k/M)^d$. For $d\le2$ there are $O(M^d)$ such quadruples. For $d=3,4$ a singleton occurrence is determined by the other three entries, giving $O(M^{d-1})$. Summing these bounds proves existence.

Use $d_j=w=1/(4pk)$ on $S$ and zero elsewhere. To bound the full overlap, consider the unsymmetrized offset $t=mb+u$, $|u|\le b/2$. For the contribution to $C(g,f^0)$ subtract $\sum_j d_j t_{j+m}$. The remainder is $D(y(u),s)_m$ with
$$
 y_j(u)=\tfrac12\int_0^{d_j}\operatorname{sgn}(u-s_j z)\,dz .
$$
For the reversed cross term use $-u,-m$. When $|u|\ge w$ these two remainders combined give
$\operatorname{sgn}(u)(D(d,s)_m-D(d,s)_{-m})/2$.
Their squared discrete norm is $O(kw^2)$ because $Jd=d$ and $Js-s$ has just two unit entries. For $|u|<w$, differencing (1) as in §2 gives squared norm $O(Rkw^2)$ since $\|y(u)\|_2^2\le kw^2/2$. The constant part $B_m$ also has squared discrete norm $O(kw^2+p\mu^4)$ by $Jd=d$ and $t_j+t_{1-j}=1-(\delta_{j0}+\delta_{j1})/2$.

The strip self-overlap is bounded by $wr_m$ in the window $|u|\le2w$ and is zero outside. Consequently
$$
 \|F-F_*\|_2^2\lesssim p^{-4}+b(kw^2+p\mu^4)+Rkw^3+
 w^3(k^2+k^4/p)=O(p^{-10/3}).
$$
For the edge term in (3), no run or gap is shorter than $b$. Hence $F-F_*=0$ up to $|t|=b$. Beyond $b$ its supremum is $O(\mu+p^{-2})$ by the overlap expansion. The edge term is $O(R(a-b)^2(\mu+p^{-2}))=O(p^{-6})$. This proves sharpness under the prohibition.

## 6. Original limit

Take primes $p\equiv3\bmod4$ and the bits of nonzero quadratic residues. There are infinitely many such primes, by considering four times a proposed finite product minus one. The quadratic sign $\chi$ is odd, with $\chi(0)=0$, and $2c_j=1+\chi(j)-1_{j=0}$. For $m\ne0$ the sum of $\chi(j)\chi(j+m)$ is $-1$, since $1+m/j$ visits every field element except 1 as $j$ runs over nonzero indices. Expansion proves (1). From (3) and §5 along this subsequence,
$$
 0\le R^{13/4}(I_R-L_R)\lesssim R^{-1/12}.
$$
This supplies the complete negative answer, with the new optimality statement confined to the expansion family above.
