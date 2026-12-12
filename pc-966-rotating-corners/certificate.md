# Finite inequalities for the branch argument

All symbols without redefinition refer to [branch.md](branch.md). Run **python3 bounds.py** with NumPy and python-flint, assertions on. No solution curves are discretized. The finite checks concern inequalities over arbitrary measurable column heights consistent with a single cut, and a scalar Fourier bound.

## A. The cut inequalities

On $0\le s\le H_{\rm box}$ and $0\le y\le\pi$, use $L$ height cells and $N$ angular cells. The two steps are $\Delta=H_{\rm box}/L$ and $\pi/N$. In a call to functional the test heights are $B\Delta$ and $T\Delta$ and the integer parameters $u,v$ are percentages. Set $D=1/Q(B\Delta)$ and $E=v/(100Q(T\Delta))$. For each cut $p\le Nb(T\Delta)/\pi\le q$ bound
$$
 J=A(0,B\Delta)-(u/100)c_0-(v/100)A(q\pi/N,T\Delta).
$$
Inside the angular average this is the integral to height $g(y)$ of $e^{-as}$ times
$$
 D[\min(s,B\Delta)-\ell(|B\Delta-s|,y)]-E\min(s,T\Delta)
 +(D-E)\ell(s,\pi-y)-\tfrac{u}{100}k_0
 +\tfrac E2[\ell(|T\Delta-s|,y+q\pi/N)+\ell(|T\Delta-s|,y-q\pi/N)],
$$
where $k_0$ is the fraction in the rim derivative. Merge the base logs before rounding.

**Enclosures.** Arb at 100 bits supplies lower floors and upper ceilings. The array arithmetic is integer. Use $S=2^{22}$ for cosines and radial exponentials and $R=10000$ for logs, heights and weights. In one cell let $r_l\le e^{-s}\le r_h$ and $c_l\le\cos y\le c_h$. Including the endpoints gives lower and upper bounds on the squared distance by
$$
 (1-r_h)^2+2r_l(1-c_h),\qquad (1-r_l)^2+2r_h(1-c_l).
$$
Use the reflected angular cell for the base log, and shift and reflect for the two translated logs. For $k_0$ use $1/2+(1-e^{-2s})/(2\,\mathrm{distance}^2)$ on the reflected cell, bounding the fraction below and optionally capping that lower bound. The log table compares integer squared distances in units $S^{-2}$ with outward-rounded $S^2\exp(2k/R)$, $-10R\le k\le R$. Floor/ceiling comparisons give valid enclosures even on equality. Only the cell touching $(0,0)$ has zero lower squared distance.

The two potentially positive logarithmic divergences in the functional occur on the $B$-edge at $y=0$, and at $s=0,y=\pi$ if $D-E<0$. For either, at distance $w$ from the relevant height, $-\ell(w,\theta)\le -\log w+w$. The integral of this upper bound over any part of a cell, divided by the **full** height step, is at most $1-\log\Delta+\Delta<11$. The code replaces the doubled fixed part in these cells by $120R^2$. In the listed tests $D<1$, $E<2$, $\min(s,B\Delta)\le 4.4$ and positive log values are bounded by $\log 2<1$. At the $B$-edge the positive contributions other than the shifted logs are at most $(4.4+11)+2$ in undoubled units. At the base edge the term with $-\ell(|B\Delta-s|,y)$ is nonpositive there since $\cos y\le0$, while the divergent base log costs at most $2\cdot11$ and the minimum term at most $4.4$. Thus even allowing for the two translated logs (combined upper contribution at most 2), the positive contribution before weighting is below 32 in full-step average units. For any partial cell the weighted contribution divided by the full step is therefore at most 32 times the cell's maximum weight. After adding the translated terms the replacement is at least $60-2\cdot11=38$ before weighting, so the code multiplies by an upper bound on the maximum weight. No infinite point value is used.

For ordinary cells product takes the larger of the two products with the rounded coefficient endpoints. The final multiplication uses the upper weight when the upper bound is positive and the lower weight otherwise. A prefix of an arbitrary length ending inside an ordinary cell is bounded by the linear interpolation of its two bounding grid sums. In the exceptional cells the full replacement bounds any partial addition. In particular maximization over grid prefixes suffices. There is no angular point sampling.

For integer safety the largest squared-distance numerator fits in $6S^2$, the division for the capped rim fraction uses at most $R S^2$, and all scalar multipliers on logs in the listed tests are below $4R+1$. With absolute log entries at most $11R$ and the rim cap, the doubled functional has magnitude below $500R^2$ before multiplying by the weight ($\le R$). The largest possible absolute total in prefix units, even allowing the code limits, is below $251R\cdot2400^2<2^{63}$. Final comparisons use Python integers.

**Cuts and strictness.** For columns before $p$ the allowed grid prefixes start at $T$, from $q$ onward they end at $T$, and between those indices all are allowed. The sum of the column maxima times $\Delta/(RN)$ bounds $J$. If $p=0$ in a height test there is the zero prefix. In this case every strictly positive allowed grid prefix is checked to be strictly negative. The first cell is ordinary there unless the replacement is positive, which would fail the test. Linear interpolation shows strict negativity even at an arbitrarily small positive height. The smooth profile has positive height almost everywhere. Endpoints shared by two cut intervals are covered.

For height tests $H_{\rm box}=H=M$, $B=L$, $T=3L/8$, $u+v=100$ and the target is $J<0$. For $m=3$ take $N=L=1760$ and $M=4.4$ as in [the threefold extension](three.md). For $m=4$ take $N=L=400$. For $5\le m\le11$ take $N=L=200$. For the extra speed tests $m=4$, $H_{\rm box}=j/10$ for $23\le j\le28$, $L=16j$, $N=360$, $B=L-16$, $T=160$, $u=0$ and the target is $J<1-v/100$. All cut endpoints and coefficients are explicit in verify(). Consecutive intervals meet and the final endpoint is checked. Zero is a legitimate unused coefficient.

## B. The remaining speed bounds

For $S$ in equation (6) of the proof, expanding the angular primitive gives
$$
 \frac b\pi\mathbb E S+\frac1\pi\sum_{n\ge1}
 [\mathbb E e^{-n(H-S)}+(-1)^{n-1}\mathbb E e^{-nS}]
 \frac{\sin(nb)}{n^2}.
$$
Integration is justified by absolute summability after taking primitives, or by first staying away from the endpoint slices. The two exponential averages are respectively
$$
 \frac{e^{-aH}-e^{-nH}}{(n-a)Q(H)},\qquad
 \frac{1-e^{-(n+a)H}}{(n+a)Q(H)}.
$$
Both decrease in $H$. Couple by the same quantile $w$, using $S=-\log(1-w+w e^{-aH})/a$, whose derivative lies in $[0,1]$. The zero-height values are one. Use 80 equal height intervals and 256 equal intervals for $b$ on $[0,\pi]$. The first 48 terms are evaluated in Arb over those boxes, using hulls of endpoint averages and the upper endpoint for the nonnegative linear term. The remaining absolute tail is at most $2/(48\pi)$. The printed bounds are rounded upwards to units of $1/10000$. All are strictly below $m/4$.
