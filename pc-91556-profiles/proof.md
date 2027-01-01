# Rigidity of near-optimal lattice velocities at one observation time

## 1. Result

Use the current [PC-91556](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91556), with the real range-$R$ cosine dispersion $E=-\sum_{m=1}^R b_m\cos(mk)/m$ and $v=E'$. On $[0,\pi]$ the hypotheses give two monotone branches, meeting at the unique maximum $v(a)=1$, with $v(0)=v(\pi)=0$. Set
$$
 t=R^2,\quad H=\log R,\quad \lambda=H/R,\quad
 I=t\sum_{j\in\mathbb Z}|\psi_j(t)|^4,\quad
 C_R=\frac{\pi}{\lambda}(I-1/2),\quad d=\min(a,\pi-a).
$$

The answer to the stated limit is **yes**, $\inf_v C_R\to1$. This limit was already proved by [Yohtaro Soga, submission 15915](https://github.com/OpenRSI-Foundation/physics-commons/issues/15915). I use Soga's estimates below. The additional result here is a necessity theorem for all nearly minimizing walks, not just a description of a trial walk.

**Theorem.** On any subsequence with $C_R$ bounded above and $d=R^{-\beta+o(1)}$, one has $0\le\beta\le1$ and
$$
 \liminf C_R\ \ge\ \min(2,3-2\beta).                  \tag{1}
$$
In particular, an interior peak bounded away from the endpoints costs at least twice the optimal first correction. No sharpness for this constrained problem is asserted.

For any sequence with $C_R\to1$, orient each walk by reflecting $v(k)\mapsto v(\pi-k)$ if needed to put the shorter branch on the left. Then $a=d=R^{-1+o(1)}$ and
$$
 \sup_{a\le k\le\pi}|v(k)-(1-k/\pi)|=O(\sqrt\lambda),\qquad
 b_m=\frac{2}{\pi m}+O(\sqrt\lambda)\quad(1\le m\le R),       \tag{2}
$$
with uniform absolute error for the oriented coefficients. In particular the relative asymptotic is uniform up to $m=o(\lambda^{-1/2})$. Moreover, with $r=H^3/R$ and $T=H^{30}$,
$$
 |\{k\in(0,\pi):|v'(k)|>2T\}|=(1+o(1))\lambda,\quad
 |\{k\in[2r,\pi]:|v'(k)|>2T\}|=o(\lambda),\quad
 \sup_{3r\le k\le\pi}|v'(k)|\le R^{o(1)} .               \tag{3}
$$
Thus the growing slopes are localized in a quantitative sense. There is no assertion of uniform convergence at the jump of the limiting odd profile, or of a unique profile under magnification of the short branch. Reflection preserves $I$ since one can take $-E(\pi-k)$ for the new energy and change variables in the Fourier integral, conjugating the amplitude up to a sign factor.

**Scope of prior work.** [Zhang and Cui, proof for proposal 13960](https://github.com/DelicateNorman/wave-packet-spreading-at-fixed-time/blob/7fc310bcefe423cb7a33bed59d685df0cd658329/proof.md) analyze the longer polynomial time regime and the baseline at $R^2$. [Soga, fixed proof](https://github.com/gawakkyu0603-bit/physics/blob/831d8a31fd6963c839d781750dc0f62fffd068b6/OpenRSI-Physics/physics-commons-pc91556/proof.md) obtains the first correction at $R^2$ itself. The present proof takes his local interference bound and matching trial as inputs, extends the length accounting and localizes the degree inequality separately near different slopes. This addresses the revised fixed-time problem throughout. No time averaging or interchange with a fixed-walk long-time expansion is used.

## 2. Inputs and the distribution of speeds

For an arc set $K$ let
$$
 U_K(j)=\frac{R}{2\pi}\int_K e^{i(jk-tE(k))}\,dk,\quad
 \|F\|_*^2=t^{-1}\sum_j|F(j)|^2,\qquad y_j=j/t .
$$
Use a speed interval as a second norm subscript to restrict the sum to $y_j$ in that interval. Write $U=R\psi$ for the full circle and $A,B$ for the two positive-branch vectors. Parseval identifies the inner product of two such vectors with the normalized length of the intersection of their arc sets.

For use below I state precisely the estimates taken from Soga, Sections 1–3, (1)–(7). Constants are uniform along any sequence with $C_R$ bounded above.

* On a monotone arc at speed distance $s$ from $y_j$ the pointwise bound is $O(1/(Rs))$. Outside its speed range enlarged by $s\ge1/t$ the squared norm is $O(1/(ts))$. These follow from the first derivative bound and summation of inverse squares. On an arc with $|v'|>T$ the pointwise bound is $O(T^{-1/2})$ by splitting at speed distance $\sqrt T/R$.
* $I-1/2$ equals the squared star norm of $|U|^2-1/2$ on $|j|\le t+R$ up to $O(1/R)$. In particular $C_R\ge-O(1/H)$. On an interval $J\subset[-1,1]$ of width $h$,
$\|U\|_{*,J}^2=h/2+O(1/t+\sqrt{(h+1/t)\lambda})$.
On any interval the squared norm is $O(h+\lambda)$. Each positive branch has preimage length $O(h+\lambda)$ in any such interval.
* With $\rho=H^2/R$ let
$$
 X(z,w)=(|z|^2+|w|^2-1/2)^2+2|zw|^2 .
$$
The crucial input, Soga (7) combined with (2) there and symmetry, is
$$
 t^{-1}\sum_{\rho\le y_j\le1-\rho} X(A(j),B(j))
 \le (I-1/2)/2+o(\lambda).                         \tag{4}
$$
This is a localized separation of the two branches using the gap between their momenta and smooth windows in speed. Orthogonality on the whole lattice alone would not justify (4).

Here is a useful consequence with an error small enough for short intervals. For $W$ the full vector or one monotone branch and $K$ its preimage of a speed interval $J$, we have
$$
 \left|\,|K|/(2\pi)-\|W\|_{*,J}^2\,\right|=O(\lambda).       \tag{5}
$$
First, each branch has squared norm $O(h+\lambda)$ on arbitrary speed intervals. Keep the preimage of the interval enlarged by $\lambda$, using the length estimate and Parseval. The two remaining parts have squared norm $O(1/(t\lambda))$ there by the leakage bound. The same local mass bound holds for any bounded union of subarcs, by the same argument, reflecting negative speeds as needed.

Now use $\langle U_K,W\rangle_*=|K|/(2\pi)$. Outside $J$ estimate this product. Inside $J$ estimate the difference from the squared norm by pairing $U_{\mathrm{domain}(W)\setminus K}$ with $W$. On either side of each edge the strips of width $\lambda$ contribute $O(\lambda)$ by the local bounds. On strips at distance $s$ to $2s$ from the closest edge, $\lambda\le s\le1$, the first factor in each error has norm $O(1/(R\sqrt s))$ by leakage and the other $O(\sqrt s)$ by local mass. Summing dyadically costs $O(H/R)$, and distances beyond one cost $O(1/R)$. This proves (5) including intervals touching the fronts.

In particular, for the increasing and decreasing inverse branches $k_1,k_2$ respectively, taking $W=U$ and $J=[y,1]$ yields uniformly on $[0,1]$
$$
 k_2(y)-k_1(y)=\pi(1-y)+O(\lambda+\sqrt{(1-y)\lambda}).       \tag{6}
$$

## 3. A steep segment in every sufficiently wide band

For each speed band $J\subset[\rho,1-\rho]$ of width $W_0\gg H^6/R$ (here the ratio tends to infinity), there is a point in its positive preimage with
$$
 |v'|\ \gtrsim\ R W_0/H^4 .                             \tag{7}
$$
The moving band matters, especially near speed one. To verify this, extend the switching argument in Soga, Section 4. For $p=|z|^2\le1/4$, minimizing $X$ over the second squared amplitude gives $p-3p^2$. For $p\ge1/4$ the minimum is $(p-1/2)^2$. Mark values of $|A|$ at most $1/4$ as low, values at least $1/2$ as high. At low indices $|A|^2\lesssim X$, at high indices $|B|^2\lesssim X$. At intermediate indices $X$ is bounded below, so by (4) there are only $O(RH)$ such indices in all. Their total squared mass on both branches is $O(\lambda)$ by $|A|^2+|B|^2\le1/2+\sqrt X$.

For indices $j$ in the band retain only the arc of the first branch within $\lambda$ of $y_j$. This costs $O(1/H)$ in amplitude at both $j$ and $j+l$ for $|l|\le t\lambda/2$. Its length is $O(\lambda)$, so after factoring out the phase $e^{il k_1(y_j)}$ the change is $O(R|l|\lambda^2)$. Hence low and high indices are at least a constant times $R/H^2$ steps apart. In the list with intermediate indices removed there are $O(H^3)$ switches, since each uses a disjoint block of intermediate indices. At least a fixed fraction of the band's indices survive. A longest run spans an interval of width $\gtrsim W_0/H^3$ with just one retained type. One whole branch has squared mass $O(\lambda)$ on that interval. By (5) its inverse arc has length $O(\lambda)$. The mean value theorem gives (7).

## 4. The full length of the fast set enters the cost

Let $m$ be the positive half-period length with $|v'|>2T$. I claim
$$
 m\ \le\ \pi(I-1/2)+o(\lambda)=C_R\lambda+o(\lambda).        \tag{8}
$$
For clarity the selection argument from Soga, Section 5, is given here with an arbitrary upper cutoff $L\lambda$, where $L$ is a fixed positive number. Stopping at just $\lambda$ would lose the extra cost in (1).

Divide $[0,\pi]$ into equal cells of length between $1/(2R)$ and $1/R$. In each cell meeting the fast set approximate $v'$ by its Taylor polynomial of degree $\lceil H\rceil$ at the left end. Iterated Bernstein gives uniform error at most $R/(\lceil H\rceil+1)!<1$. Keep where the polynomial has modulus above $3T/2$. This covers the fast set in that cell and lies where $|v'|>T$. It has $O(H)$ components, total length $\gtrsim1/(RH^2)$ by the polynomial Markov bound at its absolute maximum (derivative at most twice degree squared times maximum divided by cell length). Add whole such selections until their length reaches $L\lambda$ or all cells are exhausted. This produces length $l$ with
$$
 \min(m,L\lambda)\le l\le L\lambda+1/R
$$
in $O_L(H^4)$ intervals, each in a monotone branch.

Set $b=H^8/R$. Clip each piece to speeds in $[2b,1-2b]$, then discard pieces of speed width at most $4b$. The length lost is $O_L(H^4 b/T)=o(\lambda)$. For each survivor $K$ trim its speed image by $b$ at both ends to form $J$. If $W$ is its entire containing branch then on $J$
$$
 |W(j)|\lesssim T^{-1/2}+1/(Rb)=o(1),\qquad
 \big|\|W\|_{*,J}-\sqrt{|K|/(2\pi)}\big|
 \lesssim (tb)^{-1/2}+\sqrt{b/T}.
$$
Indeed, the branch outside $K$ has a speed margin $b$. To control $U_K$ outside $J$ remove margins $2b$ from its original image, costing $O(b/T)$ squared norm by Parseval, and use leakage for the core. The sum of the squared errors is $O_L(H^4/(tb)+H^4 b/T)=o(\lambda)$.

The intervals $J$ do not overlap on the same branch. Where only one branch is selected its small amplitude gives $X\ge(1-o(1))|W|^2$ by the quadratic bound in Section 3. Where both are selected their squared amplitudes are $o(1)$ and the first square in $X$ exceeds their sum. Thus the left side of (4) is at least $l/(2\pi)-o(\lambda)$, using the triangle inequality on the vector of norms and $l=O_L(\lambda)$. This proves $\min(m,L\lambda)\le C_R\lambda+o(\lambda)$. Taking $L$ strictly larger than a fixed upper bound for $C_R$ forces exhaustion and proves (8).

## 5. A local degree bound

Use circular distance. For $x$ with $|v'(x)|\ge R^{\gamma-o(1)}$, $\gamma>0$ fixed, the part of the fast set in the full circular ball of radius $r=H^3/R$ about $x$ has length at least
$$
 (2\gamma-o(1))\lambda .                              \tag{9}
$$
Indeed put $N=\lceil R/H^2\rceil$, $h=\lceil H\rceil$ and multiply $v'(k)$ by
$$
 \left(\frac{\sin(N(k-x)/2)}{N\sin((k-x)/2)}\right)^{2h}.
$$
The multiplier is one at the center by continuity, at most one in absolute value, and a trigonometric polynomial of degree $h(N-1)=o(R)$. Outside the ball the product has modulus at most $R(\pi/H)^{2h}\le1$ by Bernstein. It is thus bounded by $2T$ except on a set of length $s$ equal to the local fast length. By [Tikhonov and Yuditskii, Theorem 1.1](https://arxiv.org/abs/1809.09726v2), with algebraic degree $2D$ for trigonometric degree $D=R+h(N-1)$,
$$
 \frac{|v'(x)|}{2T}\le \cosh\left(2D\operatorname{arcosh}(\sec(s/4))\right).
$$
Here $s\le2r\to0$ and $\operatorname{arcosh}(\sec(s/4))\sim s/4$. Taking logarithms gives (9). The new point is that disjoint balls can now be charged separately. In half-period length, a center farther than $r$ from both endpoints contributes the full (9). A center within $r$ of an endpoint contributes at least half of (9) in the corresponding endpoint interval of length $2r$, by evenness and periodicity.

## 6. Separating the peaks and identifying the profile

Apply (7) to $[1/3,2/3]$ to obtain $x_0$ with exponent $\gamma=1$ in (9). Thus $m\ge(1-o(1))\lambda$. By (8) every sequence with bounded upper cost has $\liminf C_R\ge1$. This includes every potential violating sequence for the infimum. Conversely the matching construction of Soga, Sections 6–7, gives $C_R\le1+o(1)$. Specifically, that input uses a normalized product of a sixth power sine window with a squared Chebyshev polynomial for which $v'$ is a positive multiple of the centered product. The degrees add to $R$, there is a single crossing on $(0,\pi)$, and the cancellation estimate there is at $t=R^2$. These hypotheses match the admissible trial class here. Together these facts give the stated $1/\pi$ limit for $(P-1/2)/\lambda$.

Now $1/R\le d\le\pi/2$ by Bernstein, giving the range of $\beta$. Pass to a subsequence realizing the liminf in (1). If it is at least 2 we are done. Otherwise $x_0$ must be within $r$ of an endpoint by (8)–(9), contributing at least $(1-o(1))\lambda$ inside its $2r$ interval. The case $\beta=1$ already follows. For $\beta<1$, use a **second speed band**
$$
 [1-2c d,1-c d]
$$
with fixed $c>0$ sufficiently small. Both its inverse arcs are within $d/2$ of $a$, by the preimage upper bound $O(2cd+\lambda)$ applied to $[1-2cd,1]$ and $\lambda=o(d)$. Hence both are at distance at least $d/2$ from either endpoint. This band lies in $[\rho,1-\rho]$ and has width much greater than $H^6/R$. By (7) and (9) we obtain an interior ball of fast length at least $(2(1-\beta)-o(1))\lambda$. It is disjoint from the first endpoint interval since $r=o(d)$. Adding the two lengths in (8) proves (1).

If $C_R\to1$, every subsequential limit of $-\log d/\log R$ must therefore be one. Orient as in Section 1. The first endpoint in the preceding argument must now be zero. Otherwise, by the mean value theorem on $[0,a]$ there is a point of slope at least $1/a=R^{1-o(1)}$ within $o(1)$ of zero. Its ball would contribute an additional $(1-o(1))\lambda$ or more, disjoint from the interval at $\pi$. This proves the two length statements in (3). If any slope at distance at least $3r$ from zero exceeded a fixed positive power of $R$ along a subsequence, (9) would again give a disjoint contribution, even when the ball crosses $\pi$ (take half). This proves the last part of (3).

Finally $0\le k_1(y)\le d=o(\sqrt\lambda)$. Substitution in (6) with $y=v(k)$ on the decreasing branch gives (2) for velocities, in fact with error $O(d+\lambda+\sqrt{(1-y)\lambda})$. The short branch contributes at most $d$ to the $L^1(0,\pi)$ error. Integrating against each sine with coefficient factor $2/\pi$ gives the stated coefficient bounds since $\int_0^\pi(1-k/\pi)\sin(mk)\,dk=1/m$. This also proves convergence of the oriented velocities to the odd sawtooth in every finite $L^p$, $1\le p<\infty$.

The argument determines a macroscopic profile and concentration scale bounds. It leaves the inner transition shape and the sharp cost for constrained peak locations open.

## References

- [Yohtaro Soga, submission 15915](https://github.com/OpenRSI-Foundation/physics-commons/issues/15915)
- [Zhang and Cui, proof for proposal 13960](https://github.com/DelicateNorman/wave-packet-spreading-at-fixed-time/blob/7fc310bcefe423cb7a33bed59d685df0cd658329/proof.md)
- [Soga, fixed proof](https://github.com/gawakkyu0603-bit/physics/blob/831d8a31fd6963c839d781750dc0f62fffd068b6/OpenRSI-Physics/physics-commons-pc91556/proof.md)
- [Tikhonov and Yuditskii, Theorem 1.1](https://arxiv.org/abs/1809.09726v2)
