# Stability uniform in cell size

This and [the physical stability theorem](physical.md) are the main additional claims beyond [issue 3667](https://github.com/OpenRSI-Foundation/physics-commons/issues/3667). Use the notation of [proof.md](proof.md). All implicit constants below may depend on the fixed positive $c,s$ only.

Take a cell of size $M$, merge coincident atoms and remove zero weights. Let $q\le M$ be the number left, and $g_i$ the cyclic gaps between consecutive sites in units of one pitch, so $\sum g_i=M$. Pad the weight list with zeros through index $M$. Then
$$
 M\sum_{i=1}^M (w_i-1/M)^2+
 \frac1M\sum_{i=1}^q \min\{(g_i-1)^2,|g_i-1|\}
 \ \le C_{c,s}(\max V_M-R). \tag{7}
$$
The constant is independent of the number, weights and separation of the sites. In particular this is a quantitative rigidity estimate in the large-cell limit. No single common rotation aligning all points to within a small fraction of a pitch is inferred.

## 1. Three nonnegative terms

Write $\eta=\max V_M-R$, $m_k=\sum_i w_i e^{2\pi ikx_i/M}$, and fix $\beta=4/5$. The proof of (2) in [proof.md](proof.md) retains more information. It gives, with a constant $c_0>0$,
$$\eta\ge c_0\left[
 M\sum_{i=1}^M (w_i-1/M)^2+
 \sum_{0<|k|\le\beta M}|m_k|^2+
 M\sum_{i:\,g_i\le3/2}w_i w_{i+1}(g_i-1)^2
 \right], \tag{8}$$
where $i+1$ is cyclic on the actual sites. Indeed:

* The diagonal excess is $\Delta(M\sum w_i^2-1)$. For each Gaussian in the mixture $\Delta>0$.
* The Fourier term dominates the indicated sum times $\min_{|t|\le\beta}\widehat h(t)>0$.
* In the off-diagonal error keep the oriented successor terms, with the appropriate period translate, exactly once each. For one site this uses the nonzero period translate. The real gap $K_*(x)-h(x)$ dominates a positive constant times $(x-1)^2$ on $[0,3/2]$. Indeed in [narrow.md](narrow.md) the lower bound on the divided difference $R(x)$ on that interval is at least $.08K_*(1)$, including limits. In [broad.md](broad.md) (5) gives strict positivity of $R$ everywhere including zero. The ratio $\operatorname{sinc}^2(\pi x)/(x-1)^2$ has a strictly positive continuous extension on the interval.

For each precision take the minimum of these three constants and one. It is measurable by the formulas for the continuous functions (use countable dense samples). Its integral against the positive finite nonzero mixing measure is positive. Finiteness of that measure follows already from the representation of the density at $u=0$. This proves (8).

Every actual site of weight below $1/(2M)$ costs at least $1/(4M)$ in the first term of (8). The number of incident gaps is at most twice the number of these sites. Thus on gaps up to $3/2$ we may replace the last term by the unweighted mean squared deviation at the cost of a constant, charging incident gaps directly to their light endpoints. We also obtain $(M-q)/M\le\eta/c_0$.

## 2. Empty intervals from the interior frequency band

Large gaps require another argument because the real error vanishes even at the integers $2,3,\ldots$. Set $r=7/10$. Define a function $b$ by
$$\widehat b(t)=\cos(\pi t/\beta)\mathbf1_{\{|t|\le\beta/2\}},\qquad \psi(x)=(r^2-x^2)|b(x)|^2.$$
The transform of $b$ is continuous, piecewise smooth and zero at the two support endpoints. Thus $b=O((1+|x|)^{-2})$ by integration by parts. The transform of $\psi$ is supported on $[-\beta,\beta]$, since multiplication by $x^2$ differentiates the transform of $|b|^2$ distributionally. Plancherel gives
$$J=\int\psi=(r^2-1/(4\beta^2))\|b\|_2^2>0.$$
In fact the ratio of the squared derivative norm of $\widehat b$ to its squared norm is $\pi^2/\beta^2$. The sign at infinity and the strict bandwidth margin are both needed.

On the circle of length $M$ set
$$Z(x)=M\sum_i w_i\sum_{\ell\in\mathbb Z}\psi(x-x_i+\ell M).$$
The mean is $J$, and by Parseval and (8),
$$\frac1M\int_0^M |Z-J|^2 dx\le\|\widehat\psi\|_\infty^2\,\eta/c_0.$$
On the part of a gap at distance at least $r$ from both ends all translates in the sum are nonpositive. Hence
$$\frac1M\sum_i(g_i-2r)_+\le\frac{\|\widehat\psi\|_\infty^2}{c_0 J^2}\eta.$$
For $g_i\ge3/2$ we have $g_i-1\le5(g_i-2r)$. This completes (7), including missing atoms and arbitrarily long gaps.

## 3. Two useful discrepancies

For any probability with $q\le M$ distinct positive sites define
$$
 W_M=\sum_{i=1}^M|w_i-1/M|,\qquad
 G_M=\frac{M-q}{M}+\sum_{i=1}^q \left|\frac{g_i}{M}-\frac1M\right|.
$$
Here $W_M$ denotes a discrepancy, distinct from the multiplier $W(t)$. Equivalently split zero-length gaps to pad to $M$. By Cauchy–Schwarz for short gaps and weights, and the preceding linear bound for long gaps and missing sites,
$$ W_M^2+G_M^2\le C_{c,s}\eta. \tag{9}$$
For $\eta\ge1$ simply use $W_M,G_M\le2$. The absolute rather than squared gap discrepancy in this consequence permits insertion and removal of a vanishing fraction of the sites.
