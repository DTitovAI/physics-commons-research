# A crossover interval and the velocity expansion of Ohmic sliding friction

Consider two identical local Ohmic half-spaces moving in steady parallel relative motion at zero temperature. Use the quasistatic TM pressure, retaining the full multiple-reflection denominator and all frequencies and wavevectors. Let $\nu=\sigma/\epsilon_0$, $\eta=v/(d\nu)$, $u=\eta^2$, and $C=(15/2)\zeta(5)$. Normalize the pressure magnitude by $P_*(u)=15\zeta(5)\hbar vu/(64\pi^2d^4)$. The known cubic small-speed law supplies this reference scale. [Pendry, §§2 and 5](https://arxiv.org/abs/cond-mat/9707190) · [Oue, Shapiro and Silveirinha, Eq. (8)](https://arxiv.org/abs/2411.13737) · [Høye and Brevik, §5](https://arxiv.org/abs/1403.6635)

## Exact positive representation

Write $r=2kd$, $c=\cos(\pi a/2)$ and $t=|1-2\omega/(v k_x)|$. Both $a$ and $t$ range from zero to one. Set $q=e^{-r}$, $g=(1-q)/r$ and $m=(1-t^2)/4$. With the Ohmic reflection coefficient $1/(1-2i\omega/\nu)$, clearing the reflection factors and changing variables gives the normalized pressure
$$
 J(u)=P/P_*(u)=C^{-1}\int
 \frac{r^3q\,c^4m}{(g+urc^2m)^2+uc^2t^2}\,dr\,da\,dt .
$$
Here $g(0)=1$. The measure $d\rho=C^{-1}r^3qc^4m\,dr\,da\,dt/g^2$ has unit mass. Indeed the angular and frequency-fraction means are $3/8$ and $1/6$, and expanding $q/(1-q)^2$ in powers of $q$ gives the remaining moment $120\zeta(5)$.

The denominator divided by $g^2$ factors as $(1+u\lambda_+)(1+u\lambda_-)$, with
$$
 \lambda_\pm=\frac{c^2}{4g^2}\left(\sqrt{1-q(1-t^2)}\ \pm t\right)^2 .
$$
Average over an extra uniform $\theta\in[0,1]$ and put $\Lambda=\theta\lambda_+ +(1-\theta)\lambda_-$. Direct integration gives
$$ J(u)=\mathbb E(1+u\Lambda)^{-2}. $$
In particular $J(0)=1$ and $(-1)^jJ^{(j)}(u)=(j+1)!\,\mathbb E[\Lambda^j/(1+u\Lambda)^{j+2}]>0$ for $u\ge0$. All moments exist since $\sqrt{\lambda_+}\le r/(1-e^{-r})\le r+1$. This establishes strict complete monotonicity for pressure normalized by its cubic law.

The first correction is
$$
 -J'(0)=\frac{7!(5/16)}{C}
 \left(\frac{\zeta(5)}{180}+\frac{\zeta(6)}{20}+\frac{2\zeta(7)}{45}\right).
$$
Indeed the two angular-averaged radial integrands are $(5/16)r^7q[(1/15)(1-q)^{-3}+(1/30)(1-q)^{-4}]/C$. Termwise integration of their nonnegative series gives the expression. Taylor's theorem for $(1+x)^{-2}$ and positivity give alternating upper and lower bounds at every finite truncation, with error at most the next term for $u\ge0$.

## Large orders and recovery from the divergent small-speed series

Let $b_j=(-1)^j J^{(j)}(0)/j!$. Then $J(\eta^2)\sim\sum_{j\ge0}(-1)^j b_j\eta^{2j}$ as $\eta\to0^+$. We obtain
$$
 b_j\ \sim\ \frac{\Gamma(2j+6)}{15\zeta(5)\sqrt\pi\,j^{5/2}} .
$$
To prove this, let $h_j(x,y)=\sum_{i=0}^j x^i y^{j-i}$. The coefficient is $\int h_j(\lambda_+,\lambda_-)\,d\rho$. In its integrand first replace $g$ by $1/r$ and the square root by one, retaining the external factor $q$. Call the resulting integral $b_j^0$. If $S=\sqrt{1-q(1-t^2)}$, then $1-q\le S\le1$ and $(S-t)/(1-q)=(1-t^2)/(S+t)$. These identities show that each $\lambda_\pm$ lies between its replacement $r^2c^2(1\pm t)^2/4$ and that value times $(1-q)^{-2}$. The measure ratio is $(1-q)^{-2}$. Positivity and homogeneity give
$$
 1\ \le b_j/b_j^0 \le
 \frac{1}{\Gamma(2j+6)}\int_0^\infty r^{2j+5}e^{-r}(1-e^{-r})^{-2j-2}\,dr
 =1+O(e^{-\delta j})
$$
for some $\delta>0$. For $r\ge j$ the extra factor is $1+O(je^{-j})$. On $r\le j$ use $r/(1-e^{-r})\le r+1$. This part is at most $e$ times the lower tail at $j+1$ of a unit-rate gamma variable of shape $2j+6$. Applying the exponential Markov inequality with $\exp(-X)$ bounds that tail by $e^{j+1}/2^{2j+6}$.

The comparison integral separates. The azimuthal factor is $\binom{2j+4}{j+2}/4^{j+2}\sim1/\sqrt{\pi j}$. With $x=(1+t)/2$ and reflection symmetry, the fraction integral is
$$
 \int_0^1 x(1-x)h_j(x^2,(1-x)^2)\,dx
 =\sum_{i=0}^j\frac{(2i+1)!(2j-2i+1)!}{(2j+3)!}
 \sim\frac{1}{2j^2}.
$$
The two endpoint terms are each $1/[(2j+2)(2j+3)]$. The other terms are bounded by $j$ times the first interior term, which is $O(j^{-4})$, by symmetry and the ratios of consecutive terms. Multiplication by $\Gamma(2j+6)/C$ proves the asymptotic.

In particular the small-speed series has zero radius of convergence, even though all its derivatives at zero exist. Its ordinary Borel transform in $\eta$ is
$$
 \mathcal B(s)=\mathbb E\!\left[\cos(s\sqrt{\Lambda})-\tfrac12 s\sqrt{\Lambda}\sin(s\sqrt{\Lambda})\right].
$$
It is analytic for $|\operatorname{Im}s|<1$ by $\sqrt\Lambda\le r+1$ and the exponential radial tail. For $|\!s\!|<1$ its coefficients are $(-1)^jb_j/(2j)!$, by dominated Taylor expansion. On the positive real line its growth is at most linear. For every physical $\eta\ge0$, integration on that line recovers the full pressure:
$$ J(\eta^2)=\int_0^\infty e^{-s}\mathcal B(\eta s)\,ds .$$
This follows from the elementary Laplace transforms of cosine and $s\sin(sx)$ and Fubini's theorem. The singularity location is sharp. The large-order result gives $b_j/(2j)!\sim32 j^{5/2}/[15\zeta(5)\sqrt\pi]$. As $y\uparrow1$,
$$
 \mathcal B(\pm iy)\sim \frac{4}{\zeta(5)}(1-y^2)^{-7/2}.
$$
For example, this Abelian limit follows by comparing the coefficients term by term with those of $(1-y^2)^{-7/2}$ after a fixed cutoff. These velocity-series statements apply within the specified frequency-independent Ohmic material law and quasistatic approximation.

## Crossover quadrature with explicit error

For fixed $r,t$, write $h=ur m$. The exact azimuthal average is
$$
 \left\langle\frac{c^4}{(g+h c^2)^2+u c^2t^2}\right\rangle_a
 =\frac{S+g}{P_0S(P_0+S+g)},\qquad
 P_0=\sqrt{(g+h)^2+u t^2},\quad S=\sqrt{2g^2+2gh+u t^2+2gP_0}.
$$
Indeed write the denominator $g^2(1+A c^2)(1+B c^2)$, with nonnegative $A,B$. Partial fractions and $\langle(1+A c^2)^{-1}\rangle=(1+A)^{-1/2}$ give the expression by setting $\alpha=\sqrt{1+A}$, $\beta=\sqrt{1+B}$, so $g\alpha\beta=P_0$ and $g(\alpha+\beta)=S$. Coincident and zero parameters follow by continuity.

At $u=1$ integrate the remaining two-dimensional function by positive Gauss–Legendre rules. Each real panel of half-width $\ell$ has a complex disc of radius $2\ell$. The bounds below apply to one complex variable with the other variable real. If the magnitude is at most $M$ on that disc, the degree $2n-1$ Taylor remainder is at most $2M4^{-n}$ on the interval. Both the integral and the $n$-point positive Gaussian rule average this remainder, giving an error at most $4M4^{-n}$ per unit length. Tensor telescoping gives $4(M_r+M_t)4^{-n}$ times each panel area.

To bound the integrand on a disc, work before angular integration with analytic factors $F_\pm=g+r c^2m\pm i ct$. At a real center both satisfy $|F_\pm|\ge g+rc^2m$ and $|F_\pm|\ge ct$. On a radial disc of radius $\Delta$ and center $x$, the change in $g=\int_0^1e^{-rv}dv$ is at most $\Delta e^{\max(0,\Delta-x)}/2$ and, for $x>\Delta$, at most $\Delta/(x-\Delta)^2$. The change due to $r c^2m$ relative to $|F_\pm|$ costs at most $\min(\Delta/x,\Delta/(4g(x)))$.

On a fraction disc centered at $\tau$ put $\delta m=\Delta(2\tau+\Delta)/4$. Write $r_l,r_h$ for the real radial endpoints, $g_0=g(r_h)$ and $m_0=(1-\tau^2)/4$. The relative variation of the first term depending on $t$ costs at most $\min(r_h\delta m/g_0,\delta m/m_0,r_h\delta m/\tau)$. The variation of the other term costs at most $\min(\Delta/g_0,\Delta/\tau)$ and also $\Delta/(2\sqrt{g_0 r_lm_0})$ when $r_l>0$. The last bound uses the arithmetic-geometric mean on $g+r c^2m_0$. Whenever the summed relative loss is below $3/4$, both factors stay nonzero and each exceeds $(1-\mathrm{loss})g_0$ in magnitude (use $g(x)$ for a radial disc). Otherwise bisect. The numerator is bounded directly by its modulus. These arguments certify analyticity and the quadrature error independently of the real-axis radical formula. All nodes, weights and error estimates use 180-bit Arb ball arithmetic.

The tail $r>R$ uses the positive bound $[120\zeta(5)(1-e^{-R})^2]^{-1}\int_R^\infty r^5e^{-r}dr$. The fraction integral keeps its whole interval, so there is no additional lost frequency tail. The order-46 calculation with $R=80$ has 181 rectangles, normalized quadrature error below $1.46\times10^{-25}$ and tail below $5.07\times10^{-28}$. A second order-54 run with $R=96$ gives the same outward-rounded numbers:
$$
 0.053378428511122594750\le J(1)\le0.053378428511122594751 .
$$
At $d=100$ nm, $v=1$ m/s and $\nu=v/d$, the corresponding pressure is between $1.38612368287901477861$ and $1.38612368287901477862$ nPa. The separate official grid uses 99,840 boxes and gives $[0.0500306961335875,0.05712958666294107]$ including its wavevector and frequency tails. The narrower interval, asymptotic proof and Borel representation accompany this benchmark result. [Arb implementation](certify_pressure.py) · [Official grid](submission/grid.json) · [SI constants](https://pml.nist.gov/cuu/pdf/wallet_2022.pdf)
