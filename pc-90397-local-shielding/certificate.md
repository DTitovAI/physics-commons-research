# Signed primitives and the reference current

This is the numerical part of the proof. Run [check.py](check.py) with Python 3 and python-flint 0.8.0. Only real interval comparisons, ball matrix inversion and complex ball quadrature with analytic branch checking enter the certificate. Inputs are printed in the source. There is no external mesh or root table.

## Mapping the polygon

Let $t_0=0,t_1=1$ and set $t_{i+1}-t_i=g_i>0$ for $1\le i\le5$, $g_0=1$. With
$4\beta=(-2,-1,2,-3,-1,-2,1)$, integrate

$$
 z'(w)=-K\prod_{i=0}^6(w-t_i)^{\beta_i}
$$

in the upper half-plane, with arguments in $(0,\pi)$ and $z(0)=0$. Along the six intervals $(t_k,t_{k+1})$, indexed from 0, the directions in degrees are $0,45,-45,90,135,225$. Require the lengths $L=(1,\sqrt2,\sqrt2,2\pi,\sqrt2,\sqrt2)$. The remaining positive ray points left and the negative ray points down. All integrals converge at the vertices and at infinity, so closure fixes these last lengths to 1 and $2\pi$. Thus the boundary runs once positively around the simple polygon $\Omega_P$. The argument principle, or its application after mapping to a disk and using uniform continuity up to the circle, proves univalence onto the polygon. The potential is $\arg w/\pi$, and the normal derivative magnitude is $G=1/(\pi t |z'(t)|)$ on the positive ray. In particular on sloping sides

$$
 |dx|=|z'(t)|\,dt/\sqrt2,\qquad G^2|dx|=dt/(\sqrt2\pi^2 t^2|z'(t)|).
$$

## Root existence

The positive decimals in the program are a center for $(g_1,\ldots,g_5,K)$. Let $F(v)$ be the six lengths divided by their targets minus one, multiplying each center variable by $1+v_i$. The code bounds $F(0)$ and $J=DF(0)$. For integration from endpoint $j=k$ or $k+1$ over fraction $f$ of side $k$ put $t=t_j\pm f g_k u^4$, $0<u<1$. Remove the endpoint power exactly. In the integrand for length this leaves $u^{3+4\beta_j}$, for flux $u^{3-4\beta_j}$. In the length Jacobian for relative gap $b$ the logarithmic derivative is

$$
 {\bf1}_{k=b}+\sum_i\beta_i\,\frac{\partial_{v_b}|t-t_i|}{|t-t_i|}.
$$

The endpoint factor uses the canceled expression. The final column is the normalized length itself. The ball integration routine encloses each smooth integral, using the analytic flag for every nonintegral power. All distances use a fixed sign. The formulas at endpoint zero for flux are never needed.

For $\|v\|_\infty\le R=10^{-11}$, each distance at a fixed fraction of a side is a nonnegative linear combination of gaps. Thus its ratio to center is $1+\theta$ with $|\theta|\le R$, also after removing an endpoint power. The same holds for the scale and length differential. On the line from 0 to $v$ each normalized length integrand has relative factors $(1+s\theta)^b$, $\sum|b|\le5$. Its second derivative in $s$ in absolute value is at most $(25+5) R^2(1-R)^{-7}$ times the center integrand by logarithmic differentiation. Integration and Taylor's theorem give

$$
 \|F(v)-F(0)-Jv\|_\infty\le32 R^2
$$

using the center length bounds. The program proves $\|J^{-1}\|_\infty(\|F(0)\|_\infty+32R^2)<R$. Hence $v\mapsto v-J^{-1}F(v)$ maps the closed cube into itself. Brouwer gives the required root. This argument needs neither uniqueness of the numerical root nor a floating-point stopping criterion.

## Primitive comparison

For each half, measure horizontal distances from the apex on the lower lip and its translate on the upper lip. The following fractions of the **parameter** intervals are taken from the indicated peak endpoint.

| Half | Lower side, fraction | Upper side, fraction | Lower horizontal width | Upper horizontal width | Separating flux mass |
|---|---|---|---|---|---|
| Left | 1, 0.5 from 2 | 5, 0.05 from 5 | $(0.21,0.30)$ | $>0.30$ | 0.07 |
| Right | 2, 0.2 from 2 | 4, 0.01 from 5 | $(0.02,0.04)$ | $>0.04$ | 0.01 |

The indices of endpoints are indices of $t$. On these lower subarcs $G^2>1/32$ and on the upper ones $G^2<1/32$ at interior points. To prove this the program subdivides each stated parameter fraction into 64 closed intervals, evaluating $G^{-4}$ below and $G^4$ above to avoid endpoint poles. Ball radii slightly enlarging a zero endpoint cause no problem for these integer powers. Hence up to the lower width the signed integral is positive for any positive distance. Beyond that width, the flux mass of just the lower subarc exceeds the last column, whereas that of the **entire** corresponding upper side is smaller. This proves (6) on each half, and by addition on every interval containing 2.

All these integral and fourth-power bounds are evaluated at the center with an additional relative guard of $10^{-8}$. This covers the entire root cube because at fixed parameter fraction the sum of absolute exponents of the perturbed factors is at most 20 (including $t$, scale and differential), and $(1-R)^{-20}-1<10^{-8}$. For the current product below the exponent sum is at most 5, so its $10^{-10}$ guard suffices.

## Independent normalization of the reference value

Write $I_q(\epsilon)=\int_0^{2\pi}-u_{q,x}(\epsilon,y)\,dy$ with $0<\epsilon<1$. Then $D(P)=\lim_{\epsilon\to0}(I_P(\epsilon)-I_0(\epsilon))$. Indeed in (4) stationarity against $w$ leaves $\int(A-I)\nabla(U+w)\cdot\nabla U$. Adding $\int\nabla w\cdot\nabla U=0$ and integrating the difference current against $U$ gives the left boundary current difference. These integrations by parts are legitimate by cutting out the two left corners, where $w$ is harmonic with zero side values, $w=O(r^2)$ and $|\nabla U|=O(1/r)$. The other sides give zero. The difference current near the left is smooth up to those corners by reflection.

By the Cauchy–Riemann equations $I_P$ is the difference of $\log|w|/\pi$ from bottom to top at the two ends of the cross-section. The bottom and top distances from their respective left corners are asymptotic to $2K\prod_{i=1}^6 t_i^{\beta_i}\sqrt t$ and $2K/\sqrt t$. With $A=4K^2\prod_{i=1}^6 t_i^{\beta_i}$ this gives $I_P=(2/\pi)\log(A/\epsilon^2)+o(1)$. For the straight rectangle the sine series with left coefficients $4/(\pi j)$ for odd $j$ gives

$$
 I_0=\frac8\pi\sum_{j\text{ odd}>0}\frac1j
 \left(e^{-j\epsilon/2}+\frac{2\cosh(j\epsilon/2)}{e^{3j}-1}\right).
$$

Summing the first part by the inverse hyperbolic tangent yields

$$
 D(P)=\frac2\pi\log(A/16)-\frac{16}\pi\sum_{j\text{ odd}>0}\frac1{j(e^{3j}-1)} .
$$

With $t=e^{-3}$ the omitted series from 31 onward is bounded by $2t^{31}/(1-t)$. The program checks (3) directly.
