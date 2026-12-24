# 3. Finite changes of scale without differentiating the coupling

Let $H(r)=\operatorname{Re}B(r)/q$. Hold the positive-time shape, Ward normalization and hierarchy fixed. Define $\Delta_h H(r)=H(e^h r)-H(r)$, with $h$ fixed, for instance $h=\log 2$. The two radii use the same physical tensor. In particular a new field normalization is not fitted at the second radius.

## Fixed-base expansion

Every $H(e^s r)$ for bounded $s$ admits a power expansion through order $N$ in **the single variable $u(r)$**, with continuous coefficients in $s$ and uniform $O(u(r)^{N+1})$ errors. Indeed use the stress expansion at $r$, replace the points by $e^s x,e^s y$ and include the factor $e^{8s}$. The union of these separated compact supports stays separated. Apply section 1 and integrate the fixed tests. Continuity of the coefficients follows also by successive uniform limits of continuous shapes. This is stronger than separate leading asymptotics at the two radii.

## A discrete lemma

Suppose $u(r)\sqrt{2bL}\to1$ with $u$ eventually positive and $V(r)=c u(r)^p+O(u(r)^{p+1})$, $p$ a positive integer. Suppose $\Delta_h V$ has a power expansion through $p+2$ with error $O(u^{p+3})$ at base $r$. Then
$$
 \Delta_h V(r)=p b h c\,u(r)^{p+2}+O(u(r)^{p+3}).
$$
For $h>0$ set $r_k=r e^{-kh}$. Telescoping gives $V(r)=\sum_{k\ge1}\Delta_h V(r_k)$. The order $p$ difference is little-oh of $u^p$ since $u(e^h r)/u(r)\to1$. If the first remaining nonzero coefficient has degree $j\le 2$, the sum diverges by fixed-sign comparison (project onto its direction for a complex coefficient). For $j>2$,
$$
 \sum_{k\ge1}u(r_k)^j \sim
 (2b)^{-j/2}\frac{L^{1-j/2}}{h(j/2-1)}
 \sim \frac{u(r)^{j-2}}{b h(j-2)} .
$$
The comparison uses the integral bounds for a decreasing power and the uniform relative limit on the entire tail $r_k\le r$. Thus degree $p+1$ is impossible, and the coefficient at $p+2$ must be $pbhc$ since the tail of the error is $O(u^{p+1})$. This includes $c=0$. For $h<0$ compare with $-\Delta_{-h}V(e^h r)$ at leading order, then use the assumed expansion at the original base for the error. For $h=0$ it is immediate. On compact sets of steps, coefficient identification is pointwise and the remainder uniform whenever the fixed-base expansions are uniform. No error is divided by a vanishing step.

## The interaction signal

With $p=4$, $c=a$, one obtains
$$
 \Delta_h H=4abh\,u^6+O(u^7),\qquad
 \frac{H(e^h r)}{H(r)}-1=4bh\,u^2+O(u^3).
$$
For $h=\log 2$ this is strictly positive at sufficiently short distances. Only stress coordinates through order seven with their little-oh remainders and fixed-label bounds through order six are needed. The **unnormalized** packet and its difference are the tests against Maxwell, where both vanish. The ratio is used only once the denominator is positive. Its coefficient is unchanged by a common multiplicative calibration. The order-six coefficient goes beyond the trace amplitude in the hypotheses.

There is a separate perturbative check. In the conventional scale-invariant stress normalization, apply the formal renormalization group equation $(\partial_{\log(\mu r)}+\beta(g)\partial_g)H=0$ to the leading $a g^4$ from the free curvature contraction with the anomaly at both ends. With $\beta(g)=-bg^3+\cdots$ the order-six logarithmic coefficient is $4ab$. Terms independent of the logarithm at this order cancel under subtraction. This formal check assumes the usual conserved stress normalization with no anomalous dimension at separated points. The rigorous estimate above used neither this equation nor a differentiable measured running coupling.

## Two consequences

* Define $Y=H^{-1/2}$ for sufficiently small $r$. The exact reciprocal-square-root difference and the expansions give
$$
 Y(r)-Y(e^h r)=\frac{2bh}{\sqrt a}+O(u)=\frac{h}{\sqrt{\kappa}}+O(u).
$$
Summing with step one in $L$ from a fixed sufficiently large initial interval gives $Y=L/\sqrt\kappa+O(\sqrt L)$. The initial values are bounded by the leading limit. In particular $u=(2bL)^{-1/2}(1+O(L^{-1/2}))$ since $H=a u^4(1+O(u))$. The ratio minus one above is $2h/L+O(L^{-3/2})$. The logarithmic scale error has thus been controlled without assuming a rate in the one-loop limit.
* Apply the lemma repeatedly to differences of $H$. Every finite linear combination of shifted packets has the same fixed-base property. For every fixed $m\ge1$,
$$
 \frac{\Delta_{h_1}\cdots\Delta_{h_m} H}{H}
 =(2b)^m(m+1)!\,\Big(\prod_i h_i\Big)u^{2m}+O(u^{2m+1}).
$$
For example $H\,\Delta_h^2 H/(\Delta_h H)^2=3/2+O(u)$ at fixed nonzero $h$. This last limit uses three radii and requires neither a group constant nor a measured coupling as input to the ratio. The expansion required grows with $m$, with no uniform claim as $m$ tends to infinity.

## Failure of a shortcut

The trace limit by itself gives no such rate for scale differences. Even a positive time spectral measure can have this defect. For a diagnostic scalar function take
$$
 G(t)=\frac{\kappa}{7!}\int_e^\infty e^{-tE}
 \frac{E^7}{(\log E)^2}\left(1+\frac{\sin(\log E)}{\sqrt{\log E}}\right)\,dE .
$$
At $L=\log(1/t)$, substitution $x=tE$ yields
$$
 t^8G(t)=\kappa L^{-2}\left(1+
 L^{-1/2}\operatorname{Im}\left[e^{iL}\Gamma(8+i)/7!\right]+O(L^{-1})\right).
$$
Indeed outside $e^{-L/2}\le x\le e^{L/2}$ the lower tail is exponentially small using $\log E\ge1$ and the upper tail smaller still. Inside, expand just the inverse powers of $L+\log x$, bounding the error by integrable log moments. Since Gamma has no zeros, a shift by $\log 2$ gives oscillations of relative order $L^{-1/2}$ along subsequences. This is a counterexample to an inference about the time-axis limit alone. It makes no claim to satisfy the matched shape expansions or the Yang–Mills identities.
