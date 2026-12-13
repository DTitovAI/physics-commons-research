# 5. A finite-distance diagnostic for a second-order closure

A quantitative check that needs neither Mellin poles nor the existence of a large-distance limit is possible. Set $d=3$, $\xi=1$, so $\beta=2$, $D(a)=3|a|I-aa^T/|a|$. Suppose the forcing charge $Q\ne0$, and its covariance has support radius $L$. Let $c=Q/(16\pi)$. At distances larger than $L$, $F_2(r)=c r^{-2}$ exactly by Section 3. Denote by $X_*$ the four points on one axis at $0,1,2,3$ translated to have zero center, and set $b=1/65536$. For every $R>2L$,
$$
 \sup_{|X-X_*|\le b}
 \left|\frac{R^4}{c^2}F_4(RX) -
   \sum_{\text{pairings }ij|kl}|x_i-x_j|^{-2}|x_k-x_l|^{-2}\right|
 \ \ge\ \frac{b^2}{1080}. \tag{20}
$$
The norm is Euclidean in the nine-dimensional centered space. This conservative lower bound concerns a neighborhood of shapes. It does not specify the error at its center.

Write $\mathcal W$ for the sum. The first term in (20) is harmonic throughout this closed ball by (9). By contrast $L_4\mathcal W(X_*)=-91/108$. To verify this, index the points from zero. For each pairing the individual pair terms vanish and its image is
$$
 g(x_i-x_j)^T\,[D_{ik}-D_{il}-D_{jk}+D_{jl}]\,g(x_k-x_l),
 \qquad g(a)=-2a/|a|^4 .
$$
The axial entries of $D$ are $2|a|$. The three contractions for $01|23$, $02|13$, $03|12$ are $0,-1/4,-16/27$.

Each pair difference moves by at most $2b$, so all lengths along the segment stay between $0.99$ and $3.01$. On it $\|D\|\le10$, $\|D'\|\le6$, $|g|\le3$ and $\|g'\|\le7$ by differentiation (all matrix norms are spectral). The bracket has norm at most $40$ and changes by at most $48b$. Thus $L_4\mathcal W$ changes by at most
$3(2\cdot14\cdot40\cdot3+9\cdot48)b<91/108-1/2$.
For the expression $E$ inside the absolute value in (20), $L_4 E\ge1/2$. The centered principal matrix obeys $\|A\|\le15$ since $\sum_{i<j}|p_i||p_j|\le3|p|^2/2$. Its trace is at most $135$, so
$$
 L_4\big((b^2-|X-X_*|^2)/540\big)=2\operatorname{tr}(A)/540\le1/2 .
$$
The minimum principle for $E$ minus this quadratic implies $E(X_*)\ge \min_{\partial B} E+b^2/540$. This proves (20).

More generally, substituting a closure into the exact moment equation and bounding its signed residual on a source-free region gives a lower bound for its possible uniform accuracy by the same comparison. One must verify the equation, sign and comparison principle for the particular model. This calculation does not presume such a scalar elliptic principle for velocity correlations in Navier–Stokes turbulence.

