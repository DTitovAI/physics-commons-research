# Three relaxation rates suffice for the peak in the specified pulsar model

Denis Titov · [PC-91427](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91427)

## Result and relation to the question

Write $v=\sigma^2$. The answer is **yes**. Every maximizing population, after merging equal rates, has at most three rates. There is also an explicit conclusion at large variance. For $1/4<v<1$ the maximizing population is unique up to splitting atoms at the same rate and relabeling. It is

$$
\begin{array}{c|ccc}
r&1&b&3\\
\ell&0&1&1\\
p&1/5&3/[5(3-b)]&4/5-3/[5(3-b)]
\end{array}
\qquad b=1+\frac53(1-v).
$$

At $v=1/4$ the last weight is zero. This describes the population optimizing the peak over time. It imposes no three-rate claim on optimization at a prescribed observation time.

Xinglang Zhang and Zhiqing Cui [posed the problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/14118). Their [note, §§2, 3, 6, 7](https://github.com/DelicateNorman/glitch-overshoot/blob/25f5ef8dbf6d713c1434e0579cbbb70dccfc75f2/proof.pdf) gives positive examples, the lag ordering, finite attainment, a quadratic majorant, and the exact support size at sufficiently small variance. In particular the three rates above occur in their construction. The new steps here are the two signs of confluent divided differences, the curvature comparison joining the two sets of contacts, and the resulting global bound and optimality assertion. We give the preparatory arguments in our notation for completeness.

## 1. Existence and a supporting quadratic

Use a probability measure $\mu$ on $[1,3]\times\{0,1\}$ with means of $\ell,r,(r-2)^2$ equal to $4/5,2,v$. A fractional lag splits linearly between the two labels at the same rate. The equations are
$$
 2x'=\int r(w-x)\,d\mu,\qquad w'=r(x-w),\qquad x(0)=0,\quad w(0)=\ell .
$$
The prime here denotes time differentiation. Set $\alpha=4/15$. The conserved mean is $(2x+\int w\,d\mu)/3=\alpha$. The squared norm $2(x-\alpha)^2+\int(w-\alpha)^2d\mu$ has derivative $-2\int r(w-x)^2d\mu$, at most $-2$ times the squared norm, by minimization of squared error at the mean. This gives uniform convergence. On bounded time intervals the solution depends continuously on the measure in the weak topology. Indeed the generator on the scalar and the continuous reservoir field has uniformly bounded norm in the maximum norm. Its exponential series converges uniformly and each finite iterate uses only continuous integrals of products of rates and lags.

Use hats for Laplace transforms in time and $*$ for causal convolution. Define $f=x'$, and let $P$ be the observed response from initial data $(1,0)$. Put $p=-P'$, and use
$$
 B(s)=\int \frac{\ell r}{s+r}d\mu,\quad
 U(s)=\int \frac{(1-\ell)r}{s+r}d\mu,\quad D=2+B+U .
$$
Eliminating $w$ gives
$$
 \widehat f=B/D,\qquad \widehat P=2/(sD),\qquad
 1-\widehat p=2/D,\qquad 1-\widehat f=(1-\widehat p)(1+U/2). \tag{1}
$$

There is a strict overshoot for every $v$. For $0<v\le1/4$ put mass $v/(1+v)$ at rate 1 with lag zero and the remainder at $2+v$ with lag chosen for the given average. For larger $v$ use the displayed three atoms. Substitution verifies the moments. In either case $D$ has one simple zero between each successive two negative rate poles and one to their left, by $D'<0$ there and the pole limits. These exhaust the zeros. At the zero nearest zero the numerator $B$ is positive since the slowest rate is uncharged. Thus the slowest term of $f$ has negative coefficient. Integrating towards the limiting value shows that $x$ exceeds $\alpha$ for late finite times.

Weak compactness and the uniform tail therefore give a maximizing pair $(\mu,T)$ with $0<T<\infty$ and $f(T)=0$. We first maximize over measures and will recover finite support below.

For $E_r(t)=e^{-rt}$, the derivative of $x(T)$ along $\mu+\epsilon(\nu-\mu)$ is $\int g_\ell(r)d(\nu-\mu)$, where
$$
 g_\ell(r)=\tfrac12 [rE_r*(\ell P-f*P)]\,(T). \tag{2}
$$
Indeed the derivative of $B/(sD)$ has kernel $r(\ell-\widehat f)/(s(s+r)D)$. Differentiation is justified by the exponential series for the bounded generator, affine in the mixture parameter, or its time-domain variation formula. Hence $\mu$ maximizes this linear functional at the prescribed moments.

The moment point is interior to the projection of the convex hull, since the first two moments of $r-2$ fill $m^2\le v\le1$ and the lag mean varies independently. A supporting hyperplane at the upper boundary over this point thus has nonzero vertical coefficient. Equivalently there exist a quadratic $Q$ of degree at most two and a constant $c$ with
$$
 g_\ell(r)\le Q(r)+c\ell,\qquad
 g_\ell(r)= Q(r)+c\ell \text{ on the support.} \tag{3}
$$
The contact functions are entire in $r$ by (2), and neither $g_\ell$ is polynomial. For $r=-R$ as $R\to+\infty$ their leading equivalents are $-e^{RT}/2$ for lag one and $f(0)e^{RT}/(2R)$ for lag zero. These follow by integrating the expansions $P(t)=1+O(t)$ and $(f*P)(t)=f(0)t+O(t^2)$ at zero, with $f(0)>0$. Each contact set on the compact interval is finite. This proves finite attainment and allows finite spectral arguments below.

## 2. What the peak time forces

In the inertia inner product the generator is self-adjoint and nonpositive, with a one-dimensional constant kernel. Thus $P$ is a positive combination of decaying exponentials and a constant, and $p(t)>0$. Let
$$
 H_r(t)=(r E_r*P)(t),\quad K_r(t)=P(t)-H_r(t)
   =e^{-rt}\left(1-\int_0^t e^{ru}p(u)\,du\right). \tag{4}
$$
Call support rates at label 0 empty and those at label 1 filled. A rate may carry both labels. For the fixed rate marginal, $2x=\int \ell H_r\,d\mu$ by (1) and $H_r'=rK_r$ in time. Exchanging lag between two rates shows that every filled value of $H_r(T)$ is at least every empty value. Also $\int\ell r K_r(T)d\mu=0$, so the smallest filled value of $H_r(T)$ is at most $P(T)$. The bracket in (4) decreases strictly in $r$, and $H_r(T)$ increases strictly wherever $H_r(T)\le P(T)$. Once above this level it stays above it. Consequently every empty rate is at most every filled rate.

Let $a$ be the smallest filled rate and $u$ the largest empty rate. The peak identity and (4) imply
$$
 u\le a,\qquad K_r(t)>0\quad(0\le t<T,\ r\le a,\ r\in[1,3]).
 \tag{5}
$$
Indeed some filled rate has $K_r(T)\ge0$ and the bracket decreases in both arguments. The mean implies $a\le9/4$.

We will need $f(t)>0$ throughout $0\le t<T$. For the merged finite system write $\widehat f=B/D$ as in (1). The ordered decay constants $\lambda$ correspond to the simple zeros $-\lambda$ described in §1. The residue has sign opposite to $B(-\lambda)$. For $\lambda<a$, all terms in $B(-\lambda)$ are positive. For $\lambda>a$, use
$$
 B(-\lambda)=-2+\int (1-\ell)\frac{r}{\lambda-r}\,d\mu ,
$$
strictly decreasing on this range when evaluated at the zeros. No zero coincides with a rate. Thus, in increasing order of $\lambda$, the nonzero coefficients of $f$ are first negative and then positive. Both signs occur since $f(0)>0$ and $f(T)=0$. Multiplying $f(t)$ by $e^{\lambda_*t}$ with $\lambda_*$ strictly between the two groups gives a strictly decreasing function. This proves the required positivity and also uniqueness of the peak for an optimizer.

## 3. Two signs for the same supporting quadratic

Use divided differences in the rate, with repeated nodes interpreted by derivatives divided by factorials. The third divided difference of $r/(s+r)$ at $r_1,\dots,r_4$ is $s/\prod_i(s+r_i)$. Let $\delta_0$ denote convolution identity. Equations (1)–(2) now give
$$
 2g_\ell[r_1,r_2,r_3,r_4]
 =[(\ell\delta_0-f)*(\delta_0-p)*E_{r_1}*E_{r_2}*E_{r_3}*E_{r_4}]\,(T).
 \tag{6}
$$
This identity holds at coincidences by smooth dependence. Notice $(\delta_0-p)*E_r=K_r$.

* If one node is at most $a$, then $g_0[r_1,r_2,r_3,r_4]<0$. Group this node with $\delta_0-p$ and use (5) and the sign of $f$ before the peak.
* For any $b>a$, $g_1[a,a,b,b]>0$. In (6), substitute the final identity in (1). Its right side becomes
$$
 [K_a*K_a*E_b*E_b*(\delta_0+U_0/2)]\,(T),
 \qquad U_0(t)=\int(1-\ell)r E_r(t)\,d\mu.
$$
This is strictly positive by (5). Strictness uses the interior of the time simplex, even when $K_a(T)=0$.

Here is the endpoint bookkeeping. For a smooth gap $h=g_\ell-Q-c\ell\le0$ with contacts $x<y$,
$$
 h[x,x,y,y]=\frac{h'(x)+h'(y)}{(y-x)^2}. \tag{7}
$$
Primes in (7) and below mean rate derivatives. At a contact the derivative is zero in the interior, nonpositive at 1 and nonnegative at 3.

The first sign applied to any two empty contacts from the support forces the smaller to be 1. Thus there are at most two empty rates. The second sign applied to $a$ and any larger filled support rate forces the latter to be 3. Thus there are at most two filled rates. It remains to exclude two of each.

## 4. Joining the two contact sets

Suppose $u>1$. As $u\le a\le9/4$, it is an interior empty contact. Put $G=Q-g_0$. Then $G'(u)=0$ and $G''(u)\ge0$. For any $r>u$,
$$
 \frac{g_0''(r)-g_0''(u)}{2(r-u)}
  =g_0[u,r,r,r]+g_0[u,u,r,r]+g_0[u,u,u,r]<0.
$$
The identity telescopes by the divided-difference recursion. All three signs use the single node $u$ in (6). Therefore $G''(r)>0$ and $G'(r)>0$ for $r>u$.

The other contact function is $g_1-Q-c=H_r(T)/2-G(r)-c$. Its rate derivative multiplied by $e^{rT}$ is
$$
 \tfrac12\left(T-\int_0^T (T-s)e^{rs}p(s)\,ds\right)-e^{rT}G'(r).
$$
This is strictly decreasing on $[u,3]$. The function itself thus has a unique maximum there, including the possibility of an endpoint. Since it is nonpositive and every filled support point is a contact in that interval, there is exactly one filled rate.

If $u=1$, there is only one empty rate and at most two filled ones by §3. This finishes the proof of $M=M_3$ for the whole open range.

## 5. Large variance

When $u>1$, §4 puts all filled mass at one rate $a\le9/4$ and all empty mass below or at it. Taking the expectation of $(r-1)(9/4-r)\ge0$ yields $v\le1/4$. Equality requires support at 1 and $9/4$, with mass $4/5$ at the latter, which forces $u=1$. Thus $v\ge1/4$ requires all empty mass at 1. Conversely, if $u=1$ the mean of the filled part is $9/4$ and its conditional variance is $(5/4)(v-1/4)$. At equality it is concentrated. Above equality it has two rates, the larger 3 by §3. The moments uniquely give the table in the result. In particular for $v>1/4$ the construction in the question actually optimizes the peak, and all three rates are necessary.
