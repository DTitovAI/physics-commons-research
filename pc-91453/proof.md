# A radius-independent range of sign persistence for two dielectric balls

Denis Titov · [PC-91453](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91453) · proposed partial result

## 1. Statement

Relabel so that $a\ge b>0$. Put $k=(\epsilon-1)/(\epsilon+1)$ and define
$$
 r_*=\max(1/2,a/d),\qquad
 \Gamma=\frac{ab}{d^2r_*(1-r_*)}.
$$

**Theorem.** Fix the two positive charges, radii and distance $d>a+b$. If $1<\epsilon_1<\epsilon_2$ and at least one of
$$
 \epsilon_2\le4,\qquad k_2^2\Gamma^3\le1/4                \tag{1}
$$
holds, then $F(\epsilon_1)\le0$ implies $F(\epsilon_2)<0$. Here $k_2=(\epsilon_2-1)/(\epsilon_2+1)$.

In particular the first condition works at any positive gap and radius ratio. The second works at all finite permittivities once
$$
 d-a-b\ge (2^{2/3}-1)b .
$$
Indeed $\Gamma=b/(d-a)$ for $a/d\ge1/2$, and otherwise $4ab/d^2\le b/(d-a)$ by $(d-2a)^2\ge0$.

[Zhang and Cui, §§1–5](https://github.com/DelicateNorman/dielectric-force-sign/blob/381bde8cd679f5794ff4c2c6ded83a6b6cfa9d29/proof.pdf) prove force decrease for equal balls, $d\ge2(a+b)$ or $1/k\ge\sqrt{2a/b}$. They also exhibit failure of force decrease while the force is positive. Our argument compares the relative growth of the three coefficients of the force. For instance at $a=100,b=1$ their material guarantee requires $k\le1/\sqrt{200}$. At $d=101.01$ we reach $k=3/5$ and at $d=101.6$ we cover every $k<1$. We leave the general close, high-contrast case open.

## 2. Expansion by number of reflections

Use inward axes and the symmetric normalization of §1 of the cited note. With $x=a/d,\ y=b/d$ the translation from the small to the large ball has entries
$$
 K_{ij}=\sqrt{xy}\binom{i+j}i x^i y^j,\quad i,j\ge0.
$$
Reverse translation uses the transpose. The fixed monopoles are $q=(Q_1/\sqrt a,Q_2/\sqrt b)$ and the induced coefficient in degree $n\ge1$ is minus the incident one times
$$
 h_n=k\,g_n,\qquad g_n=\frac{2n}{2n+1-k}.
$$
These are the multipole interface equations for identical permittivities. Write $J$ for the symmetric off-diagonal translation on the two lists, subscripts $0,+$ for monopoles and positive degrees, and $h$ for the diagonal on positive degrees. Eliminating the induced coefficients gives the energy up to a distance-independent constant as
$$
 \tfrac12 q^T[J_{00}-J_{0+}(h^{-1}+J_{++})^{-1}J_{+0}]q.
$$
Equivalently the second term is obtained by minimizing the quadratic energy over the induced moments. At contact the row sums of the opposite translations are reciprocal, giving operator norm at most one by Schur's test. At a positive gap the norm is at most $(a+b)/d$ by factoring out the geometric diagonal scalings. The Neumann expansion converges and can be differentiated locally in $d,k$. For example on a smaller positive gap and with slightly larger $k<1$ it majorizes the differentiated series on a neighborhood by absorbing polynomial factors in total degree and path length.

A path from one monopole to another with $m$ positive internal indices $n_1,\ldots,n_m$ alternates balls. Its energy matrix entry has sign $(-1)^m$, the product of its translations and its internal $h_{n_i}$. Passing to $dF$ multiplies by
$$
 w=m+1+2\sum_i n_i,
$$
the total power of $1/d$. Divide $dF$ by $\sqrt{xy}$ and write
$$
 \mathcal F=q_1 q_2 B-\tfrac12(q_1^2 A+q_2^2 C).
$$
The diagonal series $A,C$ use odd $m$ and have positive terms. The cross series $B$ starts with 1 and uses even $m=2l>0$ once, by symmetry. All path magnitudes have logarithmic derivative in $k$ equal to
$$
 m+\sum_i \frac{k}{2n_i+1-k}.                             \tag{2}
$$

We will find a common slope $\lambda$ at each $k$ in the stated ranges with
$$
 kA'\ge\lambda A,\quad kC'\ge\lambda C,\quad kB'<\lambda B
 \tag{3}
$$
(primes here denote $k$ derivatives). Then $\mathcal F/B$ strictly decreases. Both sufficient ranges are downward closed in $k$, so (3) implies the theorem even at an initial force zero.

## 3. Diagonal and cross estimates

Always $\lambda=1$ is a lower slope on both diagonal series. For $d_0=14/25\le k\le3/5$ improve this to $1+\delta(r)$ with $r=a/(a+b)$ and
$$
 M(r)=\frac{3+r^2}{(1-r^2)(3-r^2)},\qquad
 \delta(r)=\frac{2d_0}{(3-d_0)(2M(r)+1-d_0)}.
$$
Indeed $m\ge3$ gives more than enough. In the $m=1$ term the weights before $h_n$ are proportional to $(2n+1)z^{2n}$ for $n\ge1$, with $z=x$ or $y$. The mean index is $M(z)\le M(r)$ by the geometric series or monotonicity under exponential tilting. For the extra slope in (2), use $2/(3-d_0)\le g_n\le1$ in numerator and denominator respectively and Jensen's inequality for $1/(2n+1-d_0)$. This gives the claimed $\delta$.

For any $r\in[1/2,1)$ with $x\le r,\ y\le s=1-r$, define $C_l(r)$ to be the positive cross path sum at $x=r,y=s,m=2l$, including $w$ and the division by $\sqrt{rs}$, setting all $h_n=1$. Evaluation at contact is only a coefficient bound, with no assumption on the solvability of a contact problem. For actual radii the geometrical factor is at most
$$
 \left(\frac{xy}{rs}\right)^{3l}.
$$
Indeed the normalized path has $l$ common powers of $xy$ and $l$ internal indices of each type, each contributing at least two more powers of its radius fraction.

Put $\sigma=k^2(xy/(rs))^3$. In $kB'-\lambda B$ the direct term is $-\lambda$. For a positive length, after extracting $\sigma^l C_l(r)$, it suffices to bound the multiplier
$$
 \left(\prod g_{n_i}\right)
 \left(2l-\lambda+\frac{k}{1-k}\sum(1-g_{n_i})\right).         \tag{4}
$$
Always $3l-1$ works for $\lambda\ge1$ by (2). For $k\le3/5$ put $c_0$ equal to an upper bound for $k/(1-k)$, at most $3/2$. At $l\ge2$ use $\prod g_{n_i}\le\exp(-\sum(1-g_{n_i}))$ and $2l-\lambda\ge c_0$ for our choices to obtain $2l-\lambda$. At $l=1$, writing $u$ for the average of the two $g$ factors, AM–GM gives the bound
$$
 u^2(2-\lambda+2c_0-2c_0 u)
 \ \le\ \frac{(2-\lambda+2c_0)^3}{27c_0^2}.
$$
All bracketed terms being bounded here are nonnegative. The three tests are therefore as follows.

| Range | Contact parameter | Upper bound on $\sigma$ | $\lambda$ | Multiplier at $l=1$ | Multiplier at $l\ge2$ |
|---|---|---|---|---|---|
| $k\le14/25$ | $a/(a+b)$ | $(14/25)^2$ | $1$ | $(39/11)^3/[27(14/11)^2]$ | $2l-1$ |
| $14/25\le k\le3/5$ | $a/(a+b)$ | $9/25$ | $1+\delta$ | $4(4-\delta)^3/243$ | $2l-1-\delta$ |
| $k^2\Gamma^3\le1/4$ | $r_*$ | $1/4$ | $1$ | $2$ | $3l-1$ |

In the last line $r_*,1-r_*$ dominate the two actual radii fractions. Denote the listed multipliers by $b_l$. It remains to verify $\sum_{l\ge1} b_l\sigma^l C_l(r)<\lambda$.
## 4. Exact contact coefficients

Replace the radii fractions by $ur,us$ with $u$ increasing to 1 and introduce a formal variable $z$ for every pair of translations. Write
$$
 M=\frac1{rsu^2}\begin{pmatrix}-s^2u^2&su\\-su&1-r^2u^2\end{pmatrix},
 \qquad M^i=\begin{pmatrix}*&B_i\\ *&D_i\end{pmatrix}.
$$
The small-to-small translation pair $K^TK$ takes the vector $(w^j)_{j\ge0}$ to the geometric vector with parameter $M\cdot w$ (fractional linear action) divided by the bottom row applied to $(w,1)^T$. This follows by summing each binomial series in turn. Starting at $w=0$, the small monopole return after $2i$ steps is $1/D_i$, and one further translation to the large monopole gives $\sqrt{rs}\,u/(D_i-suB_i)$. In §§4–5 only, replace the force notation $B$ by a local series variable of the same name. Define series $A_r,B$ with coefficients $1/D_i$ and $u/(D_i-suB_i)$ respectively. The opposite diagonal series $A_s$ swaps $r,s$. These unrestricted paths allow intermediate returns to either monopole. The letter $B_i$ in the matrix power denotes an entry, distinct from a coefficient of the series $B$.

The two by two matrix of unrestricted returns, with one formal factor $\sqrt z$ per step, has diagonal $A_s,A_r$ and off-diagonal $\sqrt{rsz}B$. Its constant term is the identity. By cutting a path at its first return to either monopole, the matrix of first returns is identity minus its inverse. Thus the normalized off-diagonal first-return series, removing $\sqrt{rsz}$, is
$$
 B/\Delta,\qquad \Delta=A_r A_s-rs z B^2.
$$
Its $u$ derivative at 1 has coefficient $C_l(r)$ at $z^l$ by the weight $w$ in §2. The normalization here only removed $\sqrt{rs}$ from the geometrical weights, leaving the initial factor $u$ to be differentiated.

For clarity, henceforth primes in this section mean $u$ derivatives at 1. The following formulas list coefficients indexed by $i\ge0$, with $A_{s,0}=1,\ A'_{s,0}=0$ also used at $s=0$.
$$
 A_{r,i}=\frac{r}{i+r},\quad
 A'_{r,i}=\frac{i(i^2-1+3r(i+1))}{3s(i+r)^2},\quad
 B_i^{\rm series}=\frac1{i+1},\quad
 B'=B+H/(rs),\quad H_i=\frac{i(i+2)}{3(i+1)}.
$$
Indeed $\det M=1$ and $\operatorname{tr} M=2+(u^{-2}-1)/(rs)$. For $i\ge1$ use $M^i=f_i M-f_{i-1}I$ with $f_0=0,f_1=1,f_{i+1}=(\operatorname{tr}M)f_i-f_{i-1}$. Induction gives $f_i(1)=i,\ f_i'=-(i^3-i)/(3rs)$. Substitution gives the displayed entries. The unrestricted series at each fixed length and their derivatives at contact follow by monotone convergence, or directly by the finite rational expressions just derived.

The apparent pole at $s=0$ cancels before interval evaluation. Write $A_r=B+sT,\ rsA_r'=H+sV$ at $u=1$, where
$$
 T_i=\frac{-i}{(i+1)(i+r)},\qquad
 V_i=\frac{-i(i^3+3i^2r+2i^2+5ir+r)}{3(i+1)(i+r)^2}.
$$
The numerator in the derivative of $B/\Delta$ is then
$$
 B A_r A_s + (H T-B V) A_s/r - B A_r A_s'
       + z B^2(rs B+H).                                  \tag{5}
$$
Divide this by $\Delta^2$ as formal series with denominator constant one. Everything used in (5) is regular on $1/2\le r\le1$, with the stated constant-term convention.

## 5. Tail and finite certificate

There is an elementary uniform bound $C_l(r)\le6l^2$ for $l\ge1$. Start at the small monopole. Allow every internal index except require the last small index $n_{2l}\ge1$. Normalize each of the first $2l$ translations by its sum over outgoing indices, which alternates between $\sqrt{r/s}$ and $\sqrt{s/r}$. These factors multiply to one. Conditional on a current index $j$, the next index has mean $(j+1)r/s$ going to the large ball and $(j+1)s/r$ going to the small one, by the binomial series. Starting at zero gives
$$
 \mathbb E n_{2i-1}=(i-1+r)/s,\qquad \mathbb E n_{2i}=i/r.
$$
The last step to the large monopole after normalization by $\sqrt{rs}$ contributes $s^{n_{2l}}\le s$ on the retained event. Therefore
$$
 C_l(r)\le s(2l+1)+2s\sum_{i=1}^l [(i-1+r)/s+i/r]
 \le (2l+1)/2+2l(l+1)\le6l^2 .
$$

[check.py](check.py) verifies all three rows of §3 on the closed interval $[1/2,1]$. The test uses the first 16 coefficients of (5) divided by $\Delta^2$, then adds $18\sum_{i\ge17}i^3\sigma^i$. For this last quantity the program expands $(17+j)^3$ and uses the first three derivatives of the geometric sum. The function $\delta(r)$ decreases, so its value at the right endpoint supplies a lower bound. The computed quantity is an upper bound for
$$
 \sum_{l\ge1} b_l\sigma^l C_l(r) - (\lambda-1).
$$
All interval endpoints are integers in units of $10^{-30}$. Multiplication takes the extrema of four products and rounds outward. Division uses an outward reciprocal of a positive interval. Final sums and interval splitting use rational numbers. Recursive bisection covers the initial interval, accepting a subinterval only after all three bounds are strictly below $999/1000$. There is an explicit failure guard on the subdivision depth. The [run](check.txt) covered 969 closed subintervals and gave upper bounds rounded up to $0.812032,\ 0.998910,\ 0.884226$ respectively. Thus (3) holds strictly on the cross side. This proves (1).

The tail bound and the interval subdivision treat arbitrarily large radius ratios. Direct truncation of the physical multipole degrees at a fixed cutoff would not have that property.
