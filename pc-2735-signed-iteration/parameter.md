# Parameter interval and error budget

Use the notation of [the proof](proof.md). Put $a_0=2/3$, $\tau=5\cdot10^{-7}$ and assume $|a-a_0|\le\tau$. Subscripts 0 on quantities below mean $a_0$. The heights satisfy $0\le z\le\min(2,1.13d)$ and $0\le h(y)\le\min(2,1.13y)$.

## 1. Variation of the volume residual

For $q(s,y)=\log D(s,y)$ and $|s|\le2$,
$$
 |q(s,y)|\le 2+2\log(\pi/\widehat y),
$$
where $\widehat y$ is angular distance to zero. This follows from $2\widehat y^2/\pi^2\le D<5$. The integral of this majorant over a half-period starting at zero is $4\pi$. The same bound holds after averaging opposite angular shifts, even for variable heights, because the majorant depends only on the angle. Also $\int_0^\pi P(s,y)\,dy=\pi$ for $s>0$.

Write $C=(L-zP)+(z-Q)(1+P)$. We have $0\le z-Q\le az^2/2$ and $|\partial_a Q|\le z^2/2$. The last term contributes at most $2\pi z^2/a$ to $|\partial_a F_a|$, by extending both positive integrals to all $s>0$. The rest is bounded by the integral of $s E_s|L-zP|$. For $s\le3z/2$ one may bound the angular integral of the absolute value by $10\pi$, giving at most $10\pi(3z/2)^2/2$. The restriction $s\le h(y)$ can be removed after taking absolute values, keeping $s\le2$.

For $3z/2<s\le2$, Taylor expand the two translated kernels in $(s,y)$ along $(-z,\pm d)$. The angular linear terms cancel. The operator norm of the Hessian of $q$ is $1/D$, by differentiating $\log(2|\sinh((s+\mathrm i y)/2)|^2)$. The angular integral of its mean over the two shifts at fraction $t$ of the path is $\pi/\sinh(s-tz)\le3\pi/s$. The integral Taylor remainder, including $sE_s$, therefore contributes at most $3\pi(d^2+z^2)$ after integration over $s$. In total
$$
 |\partial_a F_a|\le 2\pi z^2/a+10\pi(3z/2)^2/2+3\pi(d^2+z^2)<80d^2.
$$
In particular the cost in $F$ is at most $0.00004d^2$.

## 2. Variation of the observation and source derivatives

For $y\ge2d$ every intermediate angular distance on either displacement path is at least $y/2$. The identity $|\nabla q|^2=(\cosh s+\cos y)/D$ gives $|L|\le1.51d(1+2\pi/y)$. For $y<2d$ use $\int |L|\le8\pi$ and $h(y)\le2.26d$. Consequently
$$
 |\partial_a W_a|\le d[2(1.13)\pi+2.26(8\pi)+1.51\pi(2+2\pi\cdot1.13)]<110d .
$$
For $d<d_*$ we also need an upper bound without the height factor. The angular log majorant over any interval of length $2d$ integrates to at most $2d(4+2\log(\pi/d))$, by centring at zero. Using both logarithmic terms and the preceding separated estimate gives
$$
 W_a/d\le25+18\log(\pi/d)\le400+18\log(d_*/d),
$$
where $d_1>10^{-5}$.

Let $N_a(v)=\int E_{h(y)}C\,w(y)v(y)\,dy$ and use the sup norm on $v$. Then
$$
 |W_a-W_0|\le0.000055d,\qquad
 \|N_a-N_0\|\le 0.0000011\|N_0\|+0.00000035d^2.                         \tag{A}
$$
Indeed the relative change of the exponential is bounded by $e^{2\tau}-1$. Also $P\le4/y$ since its maximum for positive $s$ is bounded by $1/\sin y$ up to $\pi/2$ and by one beyond. Hence $\int(1+P)w\le\pi(0.02+4\cdot0.08)$, and the remaining term follows from $|\Delta Q|\le\tau z^2/2$. The norm here is the integral of the absolute kernel.

## 3. Bulk

By [the finite enclosure](bounds.md), $W_0/d>0.5$, $wW_0/d^2>0.003$, $\|\mathcal K\|<1.8$ and $e_i<0.4$. Thus $\|N_0\|/(wW_0)<2.2$. The relative change of $W$ is at most $0.00011$. The change in the normalized row has norm at most
$$
 \frac{(0.0000011+0.00011)2.2+0.00000035/0.003}{1-0.00011}<0.0004.
$$
The polygon calculation gives $|F_0(d,H(d);H)|<0.008wW_0$ using the row lower bound, uniformly over the independent graph and height entering $W_0$. Since $e^{aw}<1.014$, the normalized central forcing in (5) is bounded by
$$
             \frac{1.014}{1-0.00011}(0.008+0.00004/0.003)<0.022 .
$$
These estimates give (5), including the claimed denominator bound.

## 4. Tip

Put $m_a=(wW_a-\|N_a\|)/d^2$, $u_0=wW_0/d^2$, and $l=\log(d_*/d)$ when $d<d_*$. The [kernel tests](bounds.md) and [polygon proof](polygon.md) give the following strict bounds. Use the row on either side when an endpoint is shared, keeping each comparison on its own side.

| Range | Lower bound on $m_0$ | Upper bound on $u_0$ | Upper bound on $\lvert F_0(d,H(d);H)\rvert/d^2$ |
|---|---:|---:|---:|
| $0<d<d_*$ | $0.97+0.057l$ | $32+1.44l$ | $0.33+0.042l$ |
| $d_*\le d\le d_1$ | $0.525$ | $8$ | $0.486$ |
| $d_1\le d\le d_b$ | $0.15$ | $8$ | $0.101$ |

At $d_1$ use the first finite interval's kernel and its own residual bound, or use the second finite interval's pair. The upper bounds for $u_0$ use $w/d<0.08$ and the near-field loop's $W_0/d<100$ on the finite range. By (A),
$$
 m_a\ge m_0-0.00000475-0.0000011 u_0,\qquad
 wW_a/d^2\le u_0+0.0000044.
$$
In each row $m_a$ exceeds $1.014$ times the last column increased inside the parentheses by $0.00004$. In each row also $m_a-0.01 wW_a/d^2>\ell(d)/16000$. Both statements follow by comparing constant and logarithmic coefficients. This proves (4) and the extra allowance used in (8).
