# Internal checks and adversarial examples

All checks here were made during preparation. There is no independent validation in this record. The proofs in [proof.md](proof.md) do not depend on fitting or numerically evaluating a critical exponent.

## 1. Exact local coefficients

The code in [moments.py](moments.py) uses an independent way of performing the pinned logarithmic derivative in §2. Write the weight of an occupied set as a product of site activities $ty^3$ with a factor $y^{-1}$ per internal bond. Removing the root, the ratio of the partition function with the root occupied to the one with it empty is its current activity times a product. Apply each neighbouring change of activity by $y^{-1}$ in turn. If the occupancy of the receiving site just before the change is $p$, the multiplier is $1+(y^{-1}-1)p$. This follows by splitting its partition function into the two values of that site. The recursion passes the root deletion and earlier changes to the next query. Convert the resulting odds $R$ to occupancy by the formal series for $R/(1+R)$. Negate its order-$k$ coefficient to obtain $g_k$. Intermediate Laurent powers are allowed.

At order $m$ a child needs only order $m-1$ because the leading activity contains $t$. Sites at distance greater than $m-1$ from the current root cannot affect the result by induction. The cache uses this exact cutoff. Integer site coordinates in base 100 are safe for the walk lengths used. Index zero of the returned array stores mass one. The computation keeps all powers of $y$ exactly and checks the degree bound and $g_k(1)=(-1)^k$.

For a separate test enumerate subsets on periodic tori of sides 3, 4 and 5, histogram the crossing bonds and divide the ordinary series $-tQ'_L/L^3$ by $Q_L$. Translation permits counting subsets of size $k$ through the origin and multiplying by $L^3/k$. The code compares all polynomial coefficients through order $\min(4,L-1)$ and checks inequality at order $L$ for sides 3 and 4. This detects the error in a proposed replacement of $L>k$ by $L\ge k$. See [moments.txt](moments.txt).

## 2. Certified real enclosures

[certify.py](certify.py) uses rational arithmetic, integer square roots rounded down and the positive series for $2\operatorname{atanh}((a-1)/(a+1))=\log a$ with the geometric upper bound on the remainder for $a\ge1$. All decimal endpoints are rounded outwards. For the weights in (1) write $u=1-t^j$ and $D=2+2c$. The inverse denominator is

$$
\frac1D\frac1{1-u+u^2/D}.
$$

The coefficient recurrence begins with $1/D,1/D$ and subtracts $1/D$ times the term two indices back from the preceding term. The coefficients are positive since the quadratic factors into $(1-pu)(1-qu)$ with $p,q>0$, $p+q=1$, $pq=1/D$. Their mass at one is one. Integrate each term against $t^{k-1}-t^{2j-k-1}$ by subtracting two instances of
$\int_0^1t^{k-1}(1-t^j)^r dt=k^{-1}\prod_{i=1}^r ij/(k+ij)$. The unused coefficient mass times the first omitted integral of the positive first monomial bounds the tail.

For the pressure table an optional upper bound on $E_N^{(1)}$ uses a single field sample $h_0>0$. With $x_0=Nh_0$, (8) gives

$$
E_N^{(1)}\le \frac{C(h_0)}N\int_0^\infty\max(1,x/x_0)\operatorname{sech}^2x\,dx
=\frac{C(h_0)}N\frac{\log(2\cosh x_0)}{x_0}.
$$

Use $\log(2\cosh x_0)=x_0+\log(1+t_0^N)$. Also $P\ge\log 2$ by Jensen and $P\ge3K+\log(1+y^3)$ by dropping the attractive internal-bond factors. In the comparison column use
$M_r=4^{-r}[\binom{2r}r+2\sum_{k=1}^r\binom{2r}{r-k}g_k]$. The two upper approximations have no fixed ordering at every coupling. At $K=0$ all mass is at $\pi$, so the $c=1$ upper approximation is exact for odd $N$. A strict inequality test there initially failed, correctly revealing equality. At $y=1/4$ the gain from the filter is at least $0.1057473101$ at ten moments. The illustrative critical lower certificate in [certify.txt](certify.txt) uses just $y=61/100$, $t=18/25$. It is weak at this order.

## 3. Mixed truncations

For [hybrid.py](hybrid.py), $r>0$, (20) gives the direct pressure truncated at $r-1$, less the integral over $t\in[0,1]$ of

$$
\frac{t^{r-1}}{8}
\left(1-\frac{1-t}2\right)^{-2r}
\left(1-\frac{1-t^j}2\right)^{-2}
\left[(1-t^{2j})M_r+2\sum_{k=1}^{j-1}(t^k-t^{2j-k})\int\lambda^r\cos(k\theta)\,d\mu\right].
$$

The square bracket is nonnegative by (9) with weight $\lambda^r$. Truncate the two inverse powers by their positive binomial expansions. The retained fraction of each full factor is smallest at $t=0$ because the ratio of the omitted to the retained sum increases with the expansion variable (each omitted power is higher than every retained power). Divide the truncated integral by the product of the two minimum fractions to get an upper bound. The truncated integral itself is a lower bound. Polynomial integration uses exact integers and common denominators. The terms $\int\lambda^r\cos(k\theta)\,d\mu$ use the binomial Fourier expansion. The $r=0$ endpoint uses the separate calculation of §2 above. The $j=1$ endpoint is checked against direct summation. For $y=3/5$ the selected split has its upper value strictly below all the other lower endpoints. The table reports the split giving the least certified upper endpoint, including ties at some boundary values. See [hybrid.txt](hybrid.txt).

## 4. Independent examples and failure modes

[stress.py](stress.py) checks the residual identity at 930 rational parameter triples with $\cos\theta$ prescribed and Fourier cosines generated by recurrence. No spin cap is assumed for an isolated pair of angles. It also uses the explicit one-dimensional transfer eigenvalues
$e^K(\cosh h\pm\sqrt{\sinh^2 h+e^{-4K}})$.
Their trace powers give the pressure correction $\log(1+r^L)/L$, $r$ the eigenvalue ratio. Cancelling those powers gives the zero cosines $2(1-e^{-4K})\cos^2(\pi(i+1/2)/L)-1$. This tests the field normalization and finite-volume bounds. The chain shows why a dimension-independent assertion of uniform little-oh in (15) would be incorrect.

For synthetic scaling tests take the even law with density proportional to $|\tan(\theta/2)|^\alpha$, $0\le\alpha<1$. Then $\lambda$ has beta parameters $(1-\alpha)/2,(1+\alpha)/2$. Summing its binomial moments in (7) gives $m(h)=\tanh^\alpha h$. Integrating the derivative of $\sin\theta\cos(k\theta)$ times the density, including the derivative of the density in the product, gives $g_1=-\alpha$ and
$(k+1)g_{k+1}=(k-1)g_{k-1}-2\alpha g_k$.
At $\alpha=1$ take the atom at $\pi$. At $\alpha=1/3$ use $u^3=\tanh h$ in (6) to get the integral in the script. Direct field quadrature is compared with (1). The $\alpha=1$ example has two different limits $(4\pm1)H$ along the parity subsequences of $j^2E_j^{(4)}$, demonstrating why the averaging step matters. These tests apart from the pointwise rational identities are floating-point diagnostics. The synthetic $\alpha=1/3$ is unrelated to any claim for the cubic exponent. See [stress.txt](stress.txt).

## 5. Limits to the inference

The exact moment commonality is a prefix assertion. In particular an infinite chain and a finite ring can agree on the entire prefix while differing at zero field. No spin-density smoothness was inserted into (13). For the cubic torus improvement (15) the proof needs a bound on nonzero Fourier modes and the structure of invariant Gibbs states. Local convergence by itself would not control a growing block. The proof takes the size limit before sending the block radius to infinity. At positive field the tilt is of order $L^2$ for the empirical spin average. At zero field the finite-torus mean spin remains zero. Neither the critical criterion nor the extrapolation in Theorem 1 implies a finite closed equation.
