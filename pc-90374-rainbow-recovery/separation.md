# A rigidity lemma for matching two perturbed rotations

Work in turns on $\mathbb R/\mathbb Z$. Write $\|s\|$ for distance to an integer. The indices here are auxiliary indices for two **fixed limit sequences**. No Diophantine hypothesis on the input profiles will be needed.

Let $a$ be irrational and let $b$ be real. Fix $0<\delta<1<K$, $K>2$, and a finite error constant $B$. For positive and negative indices of large magnitude, suppose
$$
 e(p)=-c/p+O(|p|^{-3}),\qquad f(q)=-d/q+O(|q|^{-3}),\qquad c,d>0.
$$
For fixed integers $i,j$ consider matches
$$
 \|(p-i)a-(q+j)b+e(p)-f(q)\|\le B/P^2,\quad
 P\le p\le 2P,\quad \delta P\le |q|\le KP. \tag{1}
$$
Each index on either side may be used only once in the family under consideration.

**Lemma.** There are arbitrarily large integer scales $P$, chosen using just $a,K$, with the following property along these scales. Apart from $o(P)$ matches, every pair satisfies
$$
 (p-i)a-(q+j)b\in\mathbb Z,\qquad p-i=(c/d)(q+j). \tag{2}
$$
In particular, a positive fraction of matches requires a nonzero integer relation of this slope. The same scales work for a finite collection of shifts and profiles with the same first rotation and cutoff.

## Choosing scales

Take reduced convergents $A/Q$ to $a$ with $|a-A/Q|\le Q^{-2}$ and let $P=\lfloor Q/(10K+20)\rfloor$. These exist with unbounded denominators by ordinary rational approximation. For large $P$,
$$
 0<|m|\le (3K+6)P\quad\Longrightarrow\quad
 \|ma\|\ge 1/Q-|m|/Q^2\ge \kappa_K/P \tag{3}
$$
for a fixed $\kappa_K>0$. Thus in any index range of length at most $(3K+6)P$, only a bounded number of integers can send $ma$ into a given arc of length $O(1/P)$. This remains true in any range of length $C P$ with $C$ fixed, by splitting it into boundedly many pieces. The bound may depend on $C$.

## Bounded gaps on the second side

Suppose, along a subsequence, that at least $\rho P$ matches violate (2), for some $\rho>0$. Keep only those matches. Sort by $q$. Among consecutive matches, a positive fraction have the same bounded positive gap $h$ on the $q$ side, after passing to a subsequence. Indeed the sum of all gaps is at most $2KP$, so all but at most $\rho P/2$ gaps are at most $4K/\rho$. Discard a gap crossing zero if needed.

Write the paired matches as $(p,q),(p+l,q+h)$. Subtracting (1) gives $\|la-hb\|=O(1/P)$. Since $|l|\le P$, (3) leaves boundedly many choices of $l$ at each scale. Keep one such $l=l_P\ne0$ occurring for at least $\rho'P$ distinct $p$, with $\rho'>0$ fixed. If $v_P$ is the representative of $la-hb$ closest to zero, subtraction gives, as an ordinary real estimate,
$$
 v_P+\frac{cl}{p(p+l)}-\frac{dh}{q(q+h)}=O(P^{-2}). \tag{4}
$$
All small terms tend to zero, so there is no integer ambiguity.

If $|l|$ tends to infinity on a subsequence, put $x=p/P$ and multiply (4) by $P^2/l$. It follows that
$$
 \left|\frac{c}{x(x+l/P)}+\frac{P^2v_P}{l}\right|=O(1/|l|).
$$
Both $x$ and $x+l/P$ lie in $[1,2]$. On that interval of admissible $x$ the first term has derivative of absolute value at least $c/8$. Hence only $O(1+P/|l|)=o(P)$ distinct $p$ qualify. This contradicts the choice of $l$. We may therefore take a fixed nonzero $l$ on a subsequence. Then $la-hb=k$ is an integer, exactly.

## Identifying the line

Go back to the original retained matches on this subsequence. Set
$$
 R=h(p-i)-l(q+j).
$$
We have $R=O(P)$ and $\|Ra\|=O(1/P)$ by (1) and $hb=la-k$. By the last observation after (3) there are only boundedly many such integers $R$. Fix a value $R=R_P$ occurring for a positive fraction of the matches. The representative $w_P$ of $(p-i)a-(q+j)b$ near zero is constant for this choice of $R$, since
$$
 h w_P\equiv R_P a\pmod 1,\qquad |w_P|=O(1/P).
$$
Take a further subsequence on which $R_P/P\to R_*$ and $P w_P\to W$. Write $x=p/P,\ y=q/P$. Every limiting point satisfies
$$
 h x-l y=R_*,\qquad W=c/x-d/y. \tag{5}
$$
There must be infinitely many limiting $x$ values. For example a finite set could be covered by intervals of arbitrarily small total length, which by spacing $1/P$ could not contain a positive fraction of the indices eventually. Neither denominator vanishes. Substituting $y=(h x-R_*)/l$ gives the polynomial identity
$$
 W x(hx-R_*)=c(hx-R_*)-dl x .
$$
Consequently $W=0$, $R_*=0$ and $ch=dl$. Now $R_P=o(P)$ and $\|R_Pa\|=o(1/P)$ force $R_P=0$ by (3). Also $hw_P$ is an integer tending to zero, so $w_P=0$. These pairs satisfy both parts of (2), contradicting how they were selected. This proves the lemma.

## Single-rotation consequence for higher precision

In applications where both rotations already equal $a$ and $c=d$, (2) gives $p-q=i+j$ outside $o(P)$ matches. The conclusion remains valid if the tolerance is reduced to $B/P^r$ for any $r\ge2$. For a fixed nonzero offset $k=p-q$, the absolute displacement difference is
$$
 |e(p)-f(p-k)|=c|k|/p^2+O(P^{-3}).
$$
For $k=0$ the first nonvanishing coefficient of $e-f$ determines the scale instead. The two tests are distinct.
