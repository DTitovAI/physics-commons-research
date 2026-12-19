# Exact conditioning on charge and first moments

All limits here are for fixed capacity $q\ge1$ and spatial dimension $m=1$ or $2$. Write $V=L^m$, $i\in\{0,\ldots,L-1\}^m$, $v_i=(1,i/L)$ and assume
$$
 (N,X/L)/V \longrightarrow (\nu,\nu/2,\ldots,\nu/2),\qquad 0<\nu<q .
$$
Use independent variables $n_i$ with probabilities proportional to $\exp(j\theta_L\cdot v_i)$ at $0\le j\le q$. Choose $\theta_L$ so that the expectation of $\sum_i v_i n_i$ is exactly $(N,X/L)$. Let $Z(t)=\sum_{j=0}^q e^{tj}$, $\lambda$ solve $(\log Z)'(\lambda)=\nu$ and $\sigma^2=(\log Z)''(\lambda)>0$. Define $H(\nu)=\log Z(\lambda)-\nu\lambda$. Use natural logs.

The parameter exists for large $L$ and tends to $(\lambda,0,\ldots,0)$. Indeed the mean map divided by $V$ has at that point the limiting derivative
$$
 \Sigma=\sigma^2\int_{[0,1]^m}(1,x)(1,x)^t\,dx>0
$$
with vectors viewed as columns. Second derivatives of the map are uniformly bounded in a neighborhood, so the local inverse has a uniform neighborhood of definition. All one-site probabilities are uniformly bounded below. Conditional on the exact integer totals the law is uniform.

## Counting formula

Write $\mu_i=E n_i$, $S_L=\sum_i H(\mu_i)$. Then
$$
 D=(1+o(1))\frac{\exp S_L}{(2\pi)^{(m+1)/2}L^{m(m+1)/2+m}\sqrt{\det\Sigma}}.
$$
In particular $\log D/V\to H(\nu)$. The determinant is $(\sigma^2)^{m+1}12^{-m}$ by centering the coordinate functions. Keeping $S_L$ accommodates dipole offsets larger than the scale of typical fluctuations.

Here is a local limit proof. Each configuration at the target has unconditioned probability $e^{-S_L}$. In Fourier inversion for the integer sums $(\sum n_i,\sum i n_i)$ take angles $(a,u)$ in $[-\pi,\pi]^{m+1}$. The one-site modulus at phase $y$ is at most $\exp(-c\sin^2(y/2))$ by the contributions of 0 and 1 to the squared modulus. On any subcube of side at least $c_0 L$,
$$
 \sum_i \sin^2((a+i\cdot u)/2)\ \ge\ c_1 V\min(1, a^2+L^2|u|^2).
$$
Indeed if some $L|u_j|$ exceeds a fixed small positive constant, the modulus of the normalized exponential sum in that coordinate for side $s$ is $|\sin(su_j/2)/(s\sin(u_j/2))|$, bounded away from one by the strict sinc bound on compact sets off zero and inverse-linear decay for large $s|u_j|$. Otherwise all phase increments from $a$ are small. For $|a|$ bounded away from zero sufficiently compared to these increments use the positive lower bound on the sine squared. Near zero compare with the quadratic and use uniform positivity of the affine Gram matrix on such subcubes.

Set $a=\alpha/\sqrt V$, $u=\beta/(L\sqrt V)$. At fixed scaled angles the centered characteristic function tends to the centered Gaussian one with covariance $\Sigma$ by Taylor expansion with total third order error $O(V^{-1/2})$. The preceding estimate gives an integrable Gaussian bound on the small-angle region and exponential suppression elsewhere. Inversion at the mean gives the formula. It also gives an upper bound $C L^{-m(m+1)/2-m}$ at any target whenever a subcube of comparable side remains, even after arbitrary deletions outside the subcube.

Consequently conditioning increases probabilities for a set of sites whose complement contains such a cube by at most a constant factor. For events on a fixed finite number of sites the ratio for any specified word tends to one. Indeed removing those sites leaves the same Gaussian limit and shifts the scaled target by $O(V^{-1/2})$. This holds uniformly in their locations, so disjoint fixed patterns have the joint iid limit.

## Chain fluctuations

For $m=1$ condition throughout on the exact totals. The linearly interpolated partial sums
$$
 W_L(t)=L^{-1/2}\sum_{i<Lt}(n_i-\mu_i)
$$
(where the formula specifies grid values) converge on $[0,1]$ to $\sigma W$ for standard Brownian motion conditioned on $\int_0^1 dW=\int_0^1 s\,dW=0$. More precisely the white noise is projected off the span of $1,s$ in $L^2[0,1]$. For finite-dimensional characteristic functions, insert the required linear combination of centered partial sums in the Fourier inversion above. Each site phase changes by $O(L^{-1/2})$. The bound still holds with a constant factor and a smaller exponent by $\sin^2(x+y)\ge \sin^2(x)/2-y^2$. Taylor expansion now yields the joint Gaussian characteristic function of the step tests and the two constraints, integrated in the constraint frequencies. Dividing by the denominator gives exactly the conditional Gaussian. For tightness, split the chain into two halves. On each half the conditional law of the increments is dominated by a constant times their product law by the subcube estimate. The product fourth moment of the sum on $r$ consecutive sites is $O(r^2)$ by independence and boundedness. Interpolation gives tightness on each half and hence on their concatenation.

In particular,
$$
 -L^{-1/2}\sum_i (t-i/L)_+(n_i-\mu_i)
 \ \Rightarrow\ -\sigma\int_0^1 (t-s)_+\,dW(s).
$$
This follows by integrating the partial sums, with at most $O(L^{-1/2})$ interpolation error on compact sets, extending the sums constantly outside $[0,1]$ with value zero on the left. Uniformly vanishing shifts of $t$ do not affect the limit.
