# An index exclusion through 31/10 for standing-wave transparency

**Claim.** In [PC-90467](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90467) every feasible index exceeds $31/10$. Consequently $n_*\ge31/10$. This is a lower bound only. We use the integral definition and the two tilted moments of [Zhang and Cui, §§7–9](https://github.com/DelicateNorman/two-wave-transparency/blob/5b9487ab6bf7a308acdb68a10a40ac40dea019bd/proof.pdf). The new step controls the entire low-height loss by the positive axial mass via a one-crossing comparison on the inverse profile. No bound on the aspect ratio enters.

## 1. Necessary identities

Use cylindrical radius $r$ in units of the body's maximal cylindrical radius $R$, $s=r^2$, top height $H(s)$ and $L=\pi/2$. Put
$$
 G_n(h)=\int_0^h\cos z\cos(nz)\,dz,\quad
 B_n(h)=\int_0^h\cos z\,\frac{z\sin(nz)}{2n}\,dz,\quad
 C_n(h)=\int_0^h\cos z\,\frac{z(\sin(nz)-nz\cos(nz))}{8n^3}\,dz .
$$
Use $G,B,C$ without arguments for composition with $H$. Write $\langle\cdot\rangle$ for integration in $s$ over the unit interval and $M_j=\langle s^jG\rangle$.

For squared transverse frequency $\lambda$ near zero the vanishing condition after azimuthal integration is
$\langle J_0(R\sqrt{\lambda s})G_{\sqrt{n^2-\lambda}}(H)\rangle=0$.
The first factor has coefficients $1,-R^2s/4,R^4s^2/64$ from the second and fourth cosine moments. The second has coefficients $G,B,C$. For each fixed body the expansions are uniform on the integration domain. Therefore
$$
 M_0=0,\qquad R^2M_1=4\langle B\rangle,\qquad
 R^4M_2=16R^2\langle sB\rangle-64\langle C\rangle.                   \tag{1}
$$
For $1<n\le3$, $G_n$ first increases and then decreases to $G_n(L)=-\cos(nL)/(n^2-1)\ge0$. This contradicts zero mean. Henceforth $3<n\le a=31/10$. Decimal constants in inequalities are exact rationals.

## 2. Uniform scalar estimates

Use
$$
 b=.0268,\quad b_+=.0464,\quad c=.0051,\quad M=.0183,\quad u=1.2 .
$$
We prove
$$
 G_n\ge-M,\quad 0\le B_n\le b_+,\quad B_n(h)\ge b\ (h\ge.7),
 \qquad C_n\le c.                                                \tag{2}
$$
The minimum of $G_n$ is at $h_*=3L/n$, with magnitude $n\sin((n-3)L/n)/(n^2-1)\le (n-3)L/(n^2-1)\le .1 L/(a^2-1)<M$. The ratio of its magnitude to $-G_n(L)$ is at most $1/(1-(.1L)^2/6)<1.005$.

For $B_n$, the maximum is at $\pi/n$, followed by decrease to $L$. On $z\le\pi/n$ the integrand decreases with $n$ by monotonicity of the sinc function there. Thus the maximum is bounded by $B_3(\pi/3)=\pi/96+\sqrt3/128<b_+$. With $d=n-3$,
$$
 B_n(L)=\frac{L\cos(dL)}{2n(n^2-1)}-\frac{\sin(dL)}{(n^2-1)^2}
 \ \ge\ \frac{L(1-(.1L)^2/2)}{2a(a^2-1)}
          -\frac{.1 L}{(a^2-1)^2}> b .
$$
Here $d/(n^2-1)^2$ is increasing on this range by differentiation. Also $B_n(.7)\ge B_a(.7)> b$. This proves the bounds on $B$, including at $n=3$ by continuity. In particular $\partial_nG_n=-2nB_n\le0$ throughout.

For $C_n$ put $f(x)=\sin x-x\cos x$. It increases up to $\pi$ and decreases from $\pi$ to $aL<2\pi$. Its first positive zero lies between $4.4$ and $3L$ since $f(4.4)>0$ and $f(3L)=-1$. Until that zero, $f(x)/x^3=\int_0^1 t^2\operatorname{sinc}(tx)\,dt$ decreases because $\operatorname{sinc}'(x)=-f(x)/x^2$. Thereafter its positive part vanishes up to $aL$. Thus $C_n(h)$ is bounded by the integral of the positive part of the integrand for $n=3$. Differentiating $G_n(L)$ twice gives $C_3(L)=\pi/(96\cdot36)+3L/(16\cdot72)$. On the discarded negative tail $z>4.4/3$, $|f(3z)|\le1$ and $\cos z\le L-z$. The correction is at most $L(L-4.4/3)^2/432$, giving (2).

## 3. The inverse-profile estimate

$G_n$ has just one interior zero, before $h_*$. Indeed it increases up to $L/n$, decreases to the negative minimum, and increases to a negative endpoint. Since $G_n(u)\ge G_a(u)>0$, (1) forces $H(0)>u$.

We claim
$$
 \langle (b-B)_+\rangle\le .1\langle G_+\rangle\le M/10.          \tag{3}
$$
For $h\in[0,u]$ use
$$
 F(h)=.1G_a(h)-(b-B_a(h))_+,\qquad w(h)=1-h/u.
$$
This changes sign just once from minus to plus. Both $G_a,B_a$ increase on $[0,.3]$. On $[.3,.7]$ the minimum of $G_a$ occurs at an endpoint and exceeds $.25$, while $B_a(.3)>b-.025$. Beyond $.7$ the deficit vanishes. Direct rational bounds give
$$
 \int_0^u w G_a>.122,\qquad
 \int_0^u w(b-B_a)_+<.011.                                    \tag{4}
$$
In particular $\int_0^u wF>0$.

For clarity, (4) and the point evaluations require only polynomial integration. Replace sine by its degree 19 Maclaurin polynomial in
$$
 G_a(h)=\frac12\sum_{\nu=a\pm1}\sin(\nu h)/\nu,\qquad
 B_a(h)=\frac1{4a}\sum_{\nu=a\pm1}\int_0^h z\sin(\nu z)\,dz .
$$
These replacements are lower bounds by the alternating remainder on $[0,5]$. For the deficit use 70 subintervals of length $.01$ up to $.7$, use the lower bound on $B_a$ at each left endpoint and integrate $w$ exactly. For $f(4.4)$ use also the degree 20 upper polynomial for cosine. The [certificate](check.py) includes the rational sums and uses $3.14159<\pi<3.14160$.

Write $r(h)$ for the normalized radial extent at height $h$. It is decreasing and concave by reflection symmetry and convexity of the meridional section. On $[0,u]$ the push-forward of $ds$ by $H$ has density $2r(-r')$. The interval is inside the height range, so the concave function is locally Lipschitz there. The ratio $r(h)/w(h)$ increases since every tangent at $h$ lies above $r(u)>0$ at $u$. Also $-r'$ increases almost everywhere in the sense of having a nondecreasing representative. Hence $2r(-r')/w$ increases. Multiplying the signed integrand $wF$ by this ratio preserves nonnegativity of its integral, by subtracting its multiplier at the sign change. A possible singularity of the ratio at $u$ is harmless since the product is integrable. On this interval $G_n\ge G_a$, and $(b-B_n)_+\le(b-B_a)_+$ by (2) and sinc monotonicity below $.7$. Above $u$ the left deficit is zero. This proves the first inequality in (3). The second follows from $M_0=0$ and $G\ge-M$.

## 4. Contradiction of the two moment requirements

We have $\langle B\rangle\ge b-M/10>0$, so $M_1>0$. By zero mean, $M_1=-\langle(1-s)G\rangle\le M/2$. For $\rho=1.34$, elimination of $R$ in (1) gives
$$
 \langle B\rangle (M_2/M_1-\rho)
 =\langle(4s-\rho)B\rangle -4 M_1\langle C\rangle/\langle B\rangle
 \ge\frac{(4-\rho)^2 b-\rho^2 b_+}{8}
 -(4-\rho) M/10-\frac{2Mc}{b-M/10}>.0009 .
$$
We used $b_+$ where the coefficient is negative, (3) where positive, and the upper bound on $C$.

For the reverse inequality we give the signed-moment argument of Zhang and Cui §9 with adjusted constants. Normalize the negative and positive parts of $G$ by their equal masses to obtain laws of $V,U$ respectively. For some separator $v$ we have $V\le v\le U$. The negative part has a nonincreasing majorant within a factor $q=1.005$, by replacing its initial portion with $H\ge h_*$ by the maximum magnitude, using §2. Layering the majorant by initial intervals gives $\mathbb E V\le q/2$ and $\mathbb E(4V/3-V^2)\le q/3$, since the initial averages of these nonnegative functions are at most $1/2,1/3$. Thus
$$
 \eta=\frac{1-\mathbb E V^2}{1-\mathbb E V}
 \le4/3+\frac{q-1}{3(1-q/2)}<\rho.
$$
As a weighted average of $1+V$ with weight $1-V$, $\eta\le1+v$. Therefore $(1-U)(1+U-\eta)\ge0$, giving
$\mathbb E U^2-\eta\mathbb E U\le1-\eta=\mathbb E V^2-\eta\mathbb E V$.
Consequently $M_2/M_1\le\eta<\rho$, a contradiction. This proves the claimed uniform exclusion.
