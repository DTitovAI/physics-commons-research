# The first correction for a Bernoulli Dirac wire at one energy

Denis Titov · [PC-91438](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91438)

## 1. Answer and provenance

Use exactly the real transfer equation, fair signs and transmission of [the question](https://github.com/OpenRSI-Foundation/physics-commons/issues/14183), with $N=4m^2$, $E=e^{-2m}$. Write $S$ for the linearly interpolated sum from zero, $j=S_N$, $H=\max S$, $B=-\min S$. Define
$$
 b_j=\operatorname{sech}^2 j,\qquad
 h(u)=\sum_{k\in\mathbb Z}(-1)^k e^{-k^2 u^2/2},
 \qquad d=\sqrt{2/\pi}\,h'(1).
$$
Let $X,Y$ be independent copies of the positive integer chain starting at 1 with transitions
$$
 p(x,x\pm1)=\frac{x\pm1}{2x}.
$$
Define two walks of distances from a peak by
$$
 Z_0=0,\quad Z_i=X_{i-1}\ (i\ge1),\qquad W_i=Y_i-1\ (i\ge0).
$$
Interpolate both linearly and put
$$
 U=\int_0^\infty(e^{-2Z_t}+e^{-2W_t})\,dt,\qquad
 f_j(v)=\frac4{4\cosh^2 j+e^{-2j}v^2}.
$$

**Theorem.** For the $C$ in the question,
$$
 \boxed{\displaystyle\lim_{m\to\infty}N\left(\mathbb E T_N(E)-C/\sqrt N\right)
 =2d\sum_{j\in2\mathbb Z}\sum_{k\in\mathbb Z}
 \left[\mathbb E f_j(e^{2k}U)-{\bf1}_{k<0}b_j\right].} \tag{1}
$$
The series is absolutely convergent. Section 7 encloses its value including the factor $2d$ in $(0.34537030,0.34537032)$. Section 6 gives arbitrarily tight finite bounds, without any averaging in energy. The two terms inside the brackets are kept together.

Zhang and Cui's [proposal note](https://github.com/DelicateNorman/dirac-wire-transmission/blob/d4fa589886fbc8faedb5ba9de5064ace8b6a0ad6/proof.pdf), especially §§4–7, supplies the hard-wall comparison, the endpoint smoothing idea and the zero correction for the strict hard-wall bridge. We include the needed arguments. Their possible cancellations and the wall layer are both relevant at this order. We exclude large internal amplification on transmitting samples by independent order choices within pairs, then resolve a single wall using the path seen from its first maximum.

All norms on vectors are Euclidean. We use the operator norm on matrices unless indicated. Constants in estimates below are independent of $m$. We take $m$ sufficiently large.

## 2. Excluding resonant returns from a large transfer

Write $M(t)$ for the transfer from zero. Its determinant is one and its inverse has the same operator norm. On a subinterval of length $s$ the norm in either direction is at most $e^s$ by the symmetric part of the generator. Put
$$
 D=8\lceil 1000\log N\rceil,\qquad A=4D,\qquad R=e^{m+A}.
$$
We claim
$$
 \Pr\{\|M(N)\|\le N^3,\ \sup_{0\le t\le N}\|M(t)\|>20R\}=O(N^{-5}). \tag{2}
$$

Indeed in this event some row first reaches norm at least $R$ on the grid of even times, say at $v$. Up to $v$ both row norms are at most $20R$ by the short-interval estimate applied from the preceding grid point, where the operator norm is at most $\sqrt2 R$. Treat a first row crossing. The other case follows by reversing all signs and conjugating by the quarter-turn matrix. For the first row $p$, second row $q$, and $u<v$,
$$
 p(v)=e^{S_v-S_u}p(u)-E\int_u^v e^{S_v-S_t}q(t)\,dt.
$$
There must be an earlier even time with $S_u=S_v-D$. Otherwise all earlier grid sums exceed $S_v-D$, and the formula from zero bounds $\|p(v)\|$ by $e^{D+2}(1+20ENR)<R$. Use the last such $u$. With $s(t)=S_t-S_u$, the formula gives $\|p(u)\|\ge R e^{-D}/2$. Moreover $-1\le s(t)\le D+6$ on this block. For the upper bound apply the same formula up to $t$, using $s\ge-1$ and $\|p(t)\|\le20R$ to get $20R\ge e^{s(t)}(R e^{-D}/2-20e ENR)$.

Reveal all sums of consecutive disjoint pairs, leaving a fair independent orientation bit at every zero pair. For every fixed even start $u$ and either sign convention, consider the first grid visits relative to $u$ to the even levels
$$
 3D/4,\ 3D/4+2,\ldots,D-2.
$$
If the grid reaches $D$, every such visit has a following pair before or ending at the first visit to $D$. Except with probability $O(N^{-6})$ simultaneously for all choices, at least $D/32$ of these following pairs are zero whenever $D$ is reached. In fact extend the random walk indefinitely. All these visits occur almost surely by recurrence. At successive first visits the following pair has zero sum with conditional probability $1/2$ by independence, and the previous trials are already known. Hoeffding's bound gives failure probability at most $e^{-D/64}$ for each start and convention. On reaching $D$ in time the tested pairs all lie in the observed segment. This argument does not condition the trials on reaching $D$ in time.

Fix $u,v$ and the convention, the pair sums and every orientation except those just selected in $[u,v]$. The grid restrictions are common to all choices. If a crossing as above is possible, $P=M(u)$ has the stated row bounds. For each choice the transfer on this block is
$$
 \operatorname{diag}(e^D,e^{-D})
 \left[I+E\begin{pmatrix}0&-I_-\\I_+&0\end{pmatrix}
 +O(\delta^2)\right],\quad
 I_\pm=\int_u^v e^{\pm2s(t)}\,dt,\quad \delta=NEe^{2D+12}.
$$
This follows by pulling out the diagonal evolution and expanding once. The same bounds hold for all choices by the grid bounds (or with an immaterial fixed factor in $\delta$). Changing a zero pair at level $h$ changes $I_+$ by $\pm c e^{2h}$ and $I_-$ by $\mp c e^{-2h}$ with the same $c=e^2+e^{-2}-2>0$. For two different assignments,
$$
 |\Delta I_+|\ge c' e^{3D/2},\qquad |\Delta I_-|\le C'e^{-3D/2}.
$$
Indeed the largest changed level dominates the lower ones by a geometric series of ratio $e^{-4}$.

In the relative matrix $M_1(N)^{-1}M_2(N)$ the common suffix and diagonal cancel, leaving the relative bracket conjugated by $P^{-1}$ on the left and $P$ on the right. The conjugated elementary matrices $e_{21},e_{12}$ have norms $\|p(u)\|^2,\|q(u)\|^2$ respectively by determinant one. Thus the norm is at least
$$
 c'' E R^2 e^{-D/2}-C'' E R^2 e^{-3D/2}-O(R^2\delta^2)-1>N^6 .
$$
Here $R^2\delta^2=o(1)$ since $D=O(\log N)$. At most one assignment can have final norm at most $N^3$. Summing $2^{-D/32}$ over at most $2(N+1)^2$ choices proves (2). No bound on the prefix conditioned on a successful future has been presumed.

## 3. Reduction to a single wall

Put $b=m-20A$, $b'=m+2A$. Discarding paths whose final norm exceeds $N^3$ costs at most $4N^{-6}$ in mean transmission, and (2) permits us to assume the prefix bound $20R$ for the other paths. The hard-wall comparison will be estimated separately.

Suppose the walk hits $b$ first among $\pm b$. Until it reaches $-b$, the first row obeys
$$
 \|e^{-S_t}p(t)-(1,0)\|\le 20NER e^b=o(1).
$$
Consequently it cannot hit $b'$ before $-b$. At the first subsequent hit $\tau$ of $-b$, the determinant gives $\|q(\tau)\|\ge e^b/2$. On the way back, until the first return to zero, the vector $e^{S_t}q(t)$ changes by at most $20NER=o(1)$ from its value at $\tau$. Thus the walk cannot hit $-b'$ before that return. It must at least get back to $-\lfloor m/2\rfloor$ to have small final norm.

For clarity, the second gambler's-ruin factor can be obtained before an independent end block. Take the last $\ell=\lfloor N/(\log N)^2\rfloor$ signs. Except with probability $O(N^{-6})$ their partial sums from the block start stay within $m/16$, by the fair-sign exponential bound and a union bound. Every suffix of this good block then has transfer and inverse norms at most $2e^{m/8}$, by pulling out the diagonal as in §2. If the return to $-\lfloor m/2\rfloor$ first occurred in this block, the prefix there would have norm at least $e^{\lfloor m/2\rfloor}/3$, an impossibility. Before the block the probability of the required sequence is at most
$$
 \frac{b'-b}{b'+b}\frac{b'-b}{b'-\lfloor m/2\rfloor}
 =O(A^2/m^2)
$$
by stopping first at $b$, then at $-b$, and dropping the time bounds. Given the path before the block, the chance of a good block and a small final transfer is at most $O((1+\log N)/\sqrt\ell)$. Indeed if the previous transfer is $P_0$, a good block of sum $x$ gives
$(I+o(1))\operatorname{diag}(e^x,e^{-x})P_0$
by the reversed diagonal estimate (factor the diagonal from the right using the path from the end, or transpose the reversed product). The row norms of $P_0$ have product at least one. Hence $x$ lies in an interval of length $O(1+\log N)$ and each atom is $O(1/\sqrt\ell)$. The product is $o(1/N)$. The same reasoning with signs interchanged applies to a lower first hit. These are bounds on necessary events only, so there is no conditioning of the independent signs on the prefix estimate.

It follows that outside the following three regions the transmission contributes $o(1/N)$:
* $H,B<b$,
* $b\le H<b',\ B<b$,
* $b\le B<b',\ H<b$.

The strict comparison $b_j{\bf1}_{H,B<m}$ also costs $o(1/N)$ outside these regions. Indeed it then requires both hits before the end. For $|j|\le 4\log N$ the second hit must be followed by the same return to half height before the good end block, with the same two ruin bounds. The end sum has a binomial atom bound, and the tail in $j$ is negligible.

In the first region $T_N=b_j+o(N^{-3})$ uniformly by diagonal extraction. In the upper region write
$$
 V=\int_0^N e^{2(S_t-m)}dt=e^{2(H-m)}U_N,\qquad
 U_N=\int_0^N e^{-2(H-S_t)}dt .
$$
After diagonal extraction the lower entry of the generator integrates to $V\le Ne^{4A}$, the absolute upper entry to at most $Ne^{-40A}$. Factor out the evolution of the lower entry alone (the shear $I+V(t)e_{21}$). The remaining generator has integral norm at most $(1+Ne^{4A})^2Ne^{-40A}$. Thus
$$
 M(N)=\operatorname{diag}(e^j,e^{-j})(I+Ve_{21})(I+o(N^{-3})).
$$
Right multiplication by a matrix this close to identity changes the transmission by $o(N^{-3})$ uniformly, so $T_N=f_j(V)+o(N^{-3})$. The lower region has identical expectation after sign reversal, including reversal of $j$.

## 4. Bridge weights

Let $p_N$ denote the free walk probabilities. For positive integers $a,c$ write $K_N(a,c;j)=\Pr(H<a,B<c,S_N=j)$. For $-c<j<a$ the image formula is
$$
 K_N(a,c;j)=\sum_{s\in\mathbb Z}
 [p_N(j+2s(a+c))-p_N(j+2c+2s(a+c))].
$$
This follows by checking the recursion and zero boundary values. At even sites $p_N(x)=\sqrt{2/(\pi N)}e^{-x^2/(2N)}+O(N^{-3/2})$ uniformly, by replacing $\cos^N t$ by $e^{-Nt^2/2}$ in Fourier inversion on $[-\pi/2,\pi/2]$, with integral error bounded by $O(\int Nt^4 e^{-c_0 Nt^2}dt)$. For $a,c=m+O(A)$ and $|j|\le4\log N$ both image sums can be stopped at $C_0\sqrt{\log N}$ with $O(N^{-4})$ error by Gaussian and binomial tail bounds.

At $(a,c)=(m,m)$ the term linear in $j/\sqrt N$ cancels by symmetry. Taylor expansion with summable Gaussian derivative bounds gives
$$
 \sum_j b_j K_N(m,m;j)=C/\sqrt N+o(1/N).
$$
For fixed even $j$ and fixed integer $k$, increasing the top wall by one gives
$$
 N\Pr(H=m+k,B<b,S_N=j)
 =N[K_N(m+k+1,b;j)-K_N(m+k,b;j)]\longrightarrow d. \tag{3}
$$
Indeed the limiting Gaussian sum at scaled walls $a/\sqrt N=c/\sqrt N=u/2$ and scaled endpoint zero is $h(u)$. Its two partial derivatives there are equal and hence both $h'(u)$. The local estimate costs $O(N^{-3/2}\sqrt{\log N})$ before scaling. Positivity of $h'(1)$ also follows from the alternating differentiated series by keeping the first two pairs and bounding its tail, or by the dual Gaussian expansion. For a uniform bound one-sided reflection gives
$$
 N\Pr(H=h_0,S_N=j)=N[p_N(2h_0-j)-p_N(2h_0+2-j)]\le C_1
$$
for $h_0\ge\max(0,j)$ at the allowed parity. Fourier inversion with an extra sine factor gives the bound.

## 5. The view from the first peak

On the event in (3), let $h_0=m+k$ and let $t$ be the first time at $h_0$. Read distances from $h_0$ back to the start and forward to the end. The former are strictly positive after the initial step, the latter nonnegative. Write $P^w_i(x,y)$ for the walk killed at $0,w$. Fix the first $q\ge1$ steps of each arm consistent with these restrictions, ending at distances $z,y$. For large $m$ the total probability of the specified words and event is exactly
$$
 2^{-2q}\sum_t
 P^{h_0+b}_{t-q}(z,h_0)\,
 P^{h_0+b+1}_{N-t-q}(y+1,h_0-j+1). \tag{4}
$$
Negative durations have zero weight. Both arms have length at least $q$ for fixed $j,k$ and large $m$. Without prescribing words the sum has prefactor $1/2$, first kernel at time $t-1$ from 1 and second at time $N-t$ from 1. We show that the conditional probability tends to $2^{1-2q}z(y+1)$.

Here are details controlling the time sum. For $i/N\in[\delta,1]$, $w/\sqrt N\to1$, $v/\sqrt N\to1/2$ and fixed $z$, the killed kernel on its allowed parity satisfies
$$
 N P^w_i(z,v)= z\,\Phi(i/N)+o(1),\qquad
 \Phi(s)=4\pi\sum_{p\ge1} p\sin(p\pi/2)e^{-p^2\pi^2s/2}.
$$
Indeed diagonalize using the sines with squared normalization $2/w$ and eigenvalues $\cos(p\pi/w)$. Pair $p,w-p$ and use a summable bound $C_\delta p e^{-c_\delta p^2}$ for $p\le w/2$. The allowed times in (4) and the unrestricted sum are the same parity $t\equiv h_0\pmod2$. Thus the interior sums have the indicated ratio in the sense of a difference $o(1/N)$ after multiplying by the indicated factor.

For use here and below, reflection and the sine integral on the positive half-line give
$$
 P^w_i(x,y)\le C_2\min\{x/(i+1),xy/(i+1)^{3/2}\},
 \qquad \sum_{i\ge0}P^w_i(x,y)\le 2\min(x,y). \tag{5}
$$
For the first bound use one or both sine factors in the integral against $\cos^i$ and bound $\sin(xu)$ by $x$ times distance to the nearer endpoint of $[0,\pi]$. The Green bound follows from the finite-interval piecewise linear solution, or by stopping at zero alone. For fixed $z$ and $v\sim\sqrt N/2$, the sum up to $\delta N$ of $P^w_i(z,v)$ is $O(z e^{-c_3/\delta})$. Indeed hit $\lfloor v/2\rfloor$ before zero with probability at most $Cz/v$, then reach $v$ within $\delta N$ with probability at most $C e^{-c_3/\delta}$ by maximal reflection, and allow all visits to $v$ thereafter by (5). The other arm has a long kernel bounded by $O_q(1/N)$. This handles both tails on letting $\delta\downarrow0$. Using (3) proves the word law. It is exactly the law in §1, since the positive chain multiplies each allowed walk probability by final height divided by initial height.

The word law also gives convergence of the integral mark. To check the tail, consider a visit to distance $l$ at least $q\ge2$ steps along an arm, summing over such times. In positive killed coordinates put $x=l$ on the left or $x=l+1$ on the right. Including the opposite arm, the unconditioned weight is bounded by sums of products of the form
$$
 P_i(1,x)P_j(x,v)P_k(1,v'),\qquad
 i\ge q-1,\quad i+j+k=N-1
$$
with the appropriate widths and endpoints (the indices here are durations). If $j$ or $k$ is longest, bound that kernel by $C x/N$ or $C/N$, sum the other two by (5) and use $\sum_{i\ge q-1}P_i(1,x)\le C x/\sqrt q$. If $i$ is longest use $C x/N^{3/2}$ and sum the other two Green functions. After multiplication by $N$ this costs $O((1+x)^2(q^{-1/2}+N^{-1/2}))$. The unit-cell integral from distance $l$ is at most $e^2 e^{-2l}$. Summing proves uniform negligibility as $q\to\infty$ after $N\to\infty$, by (3). Thus $U_N$ converges in conditional law to $U$. Finiteness of $U$ also follows from §6.

For dominated summation in (1), uniformly in the upper region and all endpoints,
$$
 N\mathbb E[U_N\,{\bf1}_{H=h_0,B<b,S_N=j}]\le C_4 .
$$
Indeed allow $H\le h_0$ and kill at $h_0+1,-b$. For a visit at distance $l$ below $h_0$, split at $N/2$ and sum the shorter kernel by the Green bound, bounding the longer by $C(l+1)/N$. Multiply by the cell bound and sum. For $k<0$ use
$0\le b_j-f_j(e^{2k}U_N)\le b_j e^{2k}U_N$.
For $k\ge0$, $U_N\ge c_*=(1-e^{-2})/2$ from the first descending step in reversed time. Hence
$$
 f_j(e^{2k}U_N)\le
 \min(4e^{-2|j|},4c_*^{-2}e^{2j-4k})
 \le 4c_*^{-1/2} e^{-|j|-k},
$$
using exponents $3/4$ and $1/4$. Apply the uniform atom bound of §4. This proves (1) from §§3–5 by dominated convergence, with the factor two from reflection. In particular all wall shifts are integer shifts and the reference indicator is strict.

## 6. Effective evaluation

For the positive chain, starting at 1, the expected number of visits to $x\ge1$ is $2x$ by the half-line Green kernel multiplied by $x$. More generally from $a$ it is $2x\min(a,x)/a$. These formulas follow from (5) on sending the far killing point to infinity. In particular
$$
 \mathbb E U\le 1+2e^2(1+e^2)\sum_{x\ge1}x e^{-2x}.
$$
This and the majorants of §5 give explicit geometric bounds to cut the two indices in (1). For each retained term stop both positive chains on first hitting $a\ge2$, keeping the forced first step. The expected omitted part of $U$ is at most
$$
 \frac{2e^2(1+e^2)}a\sum_{x\ge1}x^2e^{-2x}.
$$
Indeed the stop is almost surely finite, since in every block of $a$ steps the conditional chance of hitting is at least $2^{-a}$ before the stop. The derivative in $U$ of $f_j(e^{2k}U)$ has absolute value at most $2 b_j e^{2k}$, sufficient after the fixed truncation. Stop also at $p$ such blocks for a probability error at most $2(1-2^{-a})^p$. The finite walks can be summed with rational probabilities and interval bounds for exponentials. Gaussian differentiation in $d$ has an elementary geometric tail. This proves computability to arbitrary precision. The analytic existence and computability arguments are independent of the code. The explicit numerical enclosure in §7 uses its integer calculation.

### Sign and a faster diagnostic

There is a strict gain in (1). Each edge $(x,x+1)$ of the positive chain, $x\ge1$, has $x+1$ upcrossings and $x$ downcrossings in expectation by the visit formula. Writing $q_0=e^{-2}$, each traversal with lower distance $h$ contributes $c_* q_0^h$. With the forced traversal included, the mean count at distance $h\ge0$ in both arms combined is $4(h+1)$. Thus
$$
 \mathbb E U=4c_* /(1-q_0)^2=2/(1-q_0).
$$
Since $1/(1+t^2)\ge1-t/2$ for $t\ge0$, the $j=k=0$ summand alone is at least $1-\mathbb E U/4$. The total absolute loss at $k<0$ is at most
$$
 \frac{\mathbb E U}{2}\frac{q_0}{1-q_0}
 \left(1+\frac{8q_0^2}{1-q_0^2}\right).
$$
It is smaller than the preceding gain, as is seen already at $q_0\le1/7$.

For a numerical check one may instead ignore edge contributions at distances beyond a cutoff, retaining returns. If the first $p$ positive-chain edges have traversal weights $w_x$, $|w_x|\le1$, and the rest weight one, the expected product starting at 1 is
$$
 \frac{\prod_{x=1}^p w_x}{\det \operatorname{tridiag}(-w_x;\,2,\ldots,2,1;\,-w_x)} .
$$
Indeed multiply the product expectation from $x$ by $x$. This gives zero at 0 and a harmonic recurrence with off-diagonal weights $w$. On the free tail the slope is one, since the probability of returning to $p+1$ from $x>p+1$ is $(p+1)/x$ by the positive-chain transform. This gives the indicated last row with right side 1. The system is invertible by comparison of absolute values with the free system and the maximum principle. In the homogeneous system an absolute maximum would have to propagate to the zero boundary. Expanding the corner cofactor gives the numerator, and the leading minor recursion has initial minors 1 and 2. For each edge multiply the current minor by the next diagonal entry and subtract the previous minor times the square of that edge weight. For $w_x=e^{-z c_*q_0^h}$ with $\Re z\ge0$, take $h=x$ on the first arm, $h=x-1$ on the second, and include the forced factor $e^{-z c_*}$. The product transforms give the exponential transform of the truncated mark. The diagnostic uses
$$
 \frac1{1+y^2}=\int_0^\infty e^{-t}\cos(yt)\,dt
 =\int_0^\infty e^{-yt}\sin(t)\,dt\qquad(y>0)
$$
with $y=e^{2k}U/(1+e^{2j})$. Its floating point quadrature is separate from the rigorous sign and finite-bounds algorithm.

## 7. An integer certificate for (1)

The value in (1) lies strictly between **0.34537030 and 0.34537032**. Here are the error bounds for the integer part of `check.py`. The earlier floating point tests do not enter this enclosure. Run the script with Python assertions enabled.

Write $q=e^{-2}$ in this section. For $j\ge0$ even let $B_j=1+q^j$, $F(y)=\mathbb E(1+y^2U^2)^{-1}$ and $A_j=\sum_{k\in\mathbb Z}(F(q^{-k}/B_j)-{\bf1}_{k<0})$. After division by $2d$ the answer is
$$
 \sum_{j=0,2,\ldots}\frac{4q^j}{B_j^2}
 \big[(2-{\bf1}_{j=0})A_j+j\big].
$$
Indeed the negative endpoint already has this argument of $F$. For the positive endpoint substitute $k'=k-j$. The reference step then moves from $k'<0$ to $k'<-j$, giving the plus sign.

* Each path traverses each distance at least once, so $U\ge1$. For negative $k$ bound the loss by $q^{-k}\mathbb E U/2$, for positive $k$ bound the gain by $4q^{2k}$. Thus $|A_j|<3$. Dropping $j\ge16$ costs at most $4\sum_{j\ge16}(j+6)q^j<2\cdot10^{-12}$. Dropping $|k|\ge15$ costs at most $q^{15}/(1-q)^2+4q^{30}/(1-q^2)<1.5\cdot10^{-13}$ per $A_j$.
* Ignore contributions with lower distance above 16, keeping all returns. Then $U_{16}\ge 1-q^{17}>0.85$ and $\mathbb E(U-U_{16})=4c_*\sum_{h\ge17}(h+1)q^h<7\cdot10^{-14}$. Since the absolute derivative of the integrand of $F$ with respect to $\log U$ is at most $1/2$, the ordinary derivative on the relevant interval is bounded by 1. This costs at most $7\cdot10^{-14}$ per term.

Write $\phi(z)=\mathbb E e^{-zU_{16}}$ and use the two determinants of §6. Rotate the Laplace integral for $(1-iyU_{16})^{-1}$ by $\pi/4$ and set $t=(1+i)B_j e^u$. For $y=q^{-k}/B_j$ the truncated expectation is the real part of
$$
 \int_{\mathbb R} v e^{-v}\phi((1-i)e^{u+2k})\,du,\qquad v=(1+i)B_j e^u .
$$
The rotation is justified first for each mark by exponential decay on the intervening arc. On $|\Im u|\le1/2$ the transform argument has positive real part. The integrand is analytic with horizontal $L^1$ norm at most $\sqrt2/(\cos(1/2)-\sin(1/2))<4$, by integrating the bound for $|v e^{-v}|$. Take step $1/12$. Shifting the Fourier integral to either strip edge bounds its modulus at frequency $\xi$ by $4e^{-|\xi|/2}$ in angular units. The vertical segments vanish by the same bound on the integrand. Periodizing at the mesh size gives an absolutely convergent Fourier series by this estimate, so the infinite trapezoid error is at most $8/(e^{12\pi}-1)<5\cdot10^{-16}$.

Keep $u=l/12$ for $-480\le l\le48$. Monotone tail integration of $\sqrt2 B_j e^u \exp(-B_j e^u)$ gives a combined truncation error below $2\cdot10^{-17}$. For $l+24k>48$ replace the transform by zero, costing less than $10^{-18}$ per integral since its modulus is then below $\exp(-0.85 e^4)<10^{-20}$ and $|ve^{-v}|<1$ on the mesh. With eight $j$ values, weights at most one, multiplicities at most two and 29 retained $k$ values, all analytic errors combined are below $10^{-9}$ before multiplication by $2d$.

The script evaluates the retained expression using complex disks in units $10^{-110}$. For products use the triangle inequality with the 1-norm bounding the centre modulus. At inversion use $r/(m(m-r))$ in unscaled coordinates for radius $r$ and $m$ the larger absolute coordinate of the centre, checking $m>r$. Three extra units cover rounding both coordinates and the radius down. Exponentials first divide the argument by 256, check the original norm bound 256, use a degree-60 Taylor polynomial with error at most $3/61!$, then square eight times. All operations on these disks are integer operations.

Finally $d=\sqrt{2/\pi}\,g$, $g=2\sum_{n\ge1}(-1)^{n+1}n^2 e^{-n^2/2}$. The first omitted term after ten is below $10^{-22}$. Comparing squares with $3.14159265358979<\pi<3.14159265358980$ gives $0.2551566410<d<0.2551566411$. The last two integer comparisons check the claimed enclosure, including the analytic errors.
