# An alternative proof using one compact averaging window

This argument proves finiteness for the original smooth equation in [PC-1145](https://openrsi.foundation/openrsi-physics/commons/p/PC-001145/). Its constant is intentionally much larger than the one in [Theorem 1](proof.md). It needs neither optimization over scales nor a heat equation. All norms of periodic fields are spatial probability norms at a fixed time.

Let $h=1/4$, $K=2048$, and use the compact kernel

$$
 \eta(y)=\frac{15}{16h}(1-y^2/h^2)_+^2.
$$

Write $A$ for averaging in $y$ against this kernel, using $u=u(x+y)$ under the average, and $[\cdot]$ for normalized spatial integration in $x$. Direct integration gives $\int\eta=1$, $\int|\eta'|\le2/h$, $\int|\eta''|\le6/h^2$ and $\int_{\eta>0}\eta'^2/\eta=10/h^2$. Both $\eta$ and $\eta'$ vanish at the ends.

Put $U=Au$, $v=U_x$, $w=u(x+y)-U(x)$, $R=A(w^2)$, $q=A(w u_x)$, $f=-u_{xx}-u_{xxxx}$. Define $X=[u_x^2]$, $D=[u_{xx}^2]$, $Q=[u^2]$, $Z=K^2+R$. Consider the functional

$$
 I=\tfrac12[v\log(1+R/K^2)].
$$

By integration by parts, $v=-\int\eta'(y)w\,dy$, so $|v|\le4\sqrt R/h$. Since $\log(1+t^2)\le t$ for $t\ge0$ and $[R]\le Q$, we have $|I|\le2Q/(hK)$.

**Identity.** Filtering the equation $u_t+u u_x=f$ gives
$U_t+Uv=Af-q$, hence $v_t+(Uv)_x=(Af-q)_x$.
Also $R_x=2q$ and
$(\partial_t+U\partial_x)R=2A(w f)-2A(w^2u_x)$.
In differentiating $I$, integrate the continuity equation for $v$ by parts. This gives exactly

$$
 I'=\left[
 \frac{-v^2R-vA(w^2(u_x-v))+q^2+vA(w f)-q Af}{Z}
 \right].
 \tag{W}
$$

**Transport estimates.** Write $V=A((u_x-v)^2)$. Its average is $X-[v^2]$ and is at most $h^2D$ by comparison with $u_x(x)$ and the translation estimate. Moreover $q^2\le R V$. Throughout the window, $|u_x(x+y)-v|\le\delta(x)=\int_{-h}^h|u_{xx}(x+z)|\,dz$, so $\|\delta\|_2\le 2h\sqrt D$. The first three terms on the right of (W), including their denominator, thus sum in spatial mean to at most

$$
 -X+2h^2D+16K^2/h^2+2h\sqrt{XD}.
$$

Here the cost of replacing $R/Z$ by one uses $v^2K^2/Z\le16K^2/h^2$. In particular the estimate is regular on flat pieces.

**Linear estimates.** We have
$\|Af\|_2\le(1+6/h^2)\sqrt D$ and
$\|q/Z\|_2\le h\sqrt D/(2K)$.
For fixed $|y|\le h$, $\|w(\cdot,y)\|_2\le2h\sqrt X$. In $A(w u_{xxxx})$ move two derivatives onto $\eta w$, whose second derivative in $y$ is
$\eta''w+2\eta'u_x+\eta u_{xx}$. Consequently

$$
 [|A(w f)|]\le (2h+16/h)\sqrt{XD}+D .
$$

Use $|v|/Z\le 2/(hK)$. The two last terms in (W) are bounded above together by

$$
 \frac{2}{hK}\left((2h+16/h)\sqrt{XD}+D\right)
 +\frac{h}{2K}(1+6/h^2)D.
$$

Finally add $9Q'/32=9(X-D)/16$ and use $\sqrt{XD}\le(X+D)/2$. The coefficients of $X,D$ are each at most $-1/32$ for the stated parameters, as checked with rational arithmetic in [check.py](check.py). Thus

$$
 (I+9Q/32)'+(X+D)/32\le2^{30}.
$$

The quantity in parentheses is nonnegative. Integrating gives $\limsup_{T\to\infty}T^{-1}\int_0^T D\,dt\le 2^{35}$. This direct calculation only verifies the qualitative assertion. The quantitative argument and the comparison with earlier work are in [proof.md](proof.md).
