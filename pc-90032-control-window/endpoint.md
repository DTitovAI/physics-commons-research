# Enclosing the coefficients at two transit times

At $b=0$ use the unitary change from $X$ to $x=X/s$, $s=12^{1/3}$. In this variable write $K(x,y)=\operatorname{Ai}(x+y)$, $B(x,y)=(x+y)^2 K(x,y)$, $v(x)=\operatorname{Ai}(x)$. If $K u=h u$ is the positive top eigenpair with $\|u\|=1$, then the quantities in [the theorem](proof.md) are
$$
 \lambda=h^2,\qquad d=\langle u,v\rangle^2/s,\qquad
 J=\frac{h}{2s}\langle u,Bu\rangle .
$$
Indeed differentiating the scaled kernel twice brings down $x+y$ by the Airy equation. In the resulting double integral for $J$, exchange $x,y$ and average the factor $x$ with $y$.

The following bounds justify [endpoint.py](endpoint.py). The only special functions required at real inputs are enclosed by Arb. The complex-variable estimates below need no numerical library.

1. Truncate at 16. Shifting the Airy integral down by $\sigma>0$ gives
$$
 |\operatorname{Ai}(z)|\le
 \frac{\exp(\sigma^3/3-\sigma\Re z+(\Im z)^2/(4\sigma))}{2\sqrt{\pi\sigma}}.
$$
For $z=16+t$, $t\ge0$, take $\sigma=4$. Both kernels in the deleted region have magnitude at most $256 e^{-128/3}e^{-3t}$ since $(16+t)^2\le256e^t$. Integrating its square with weight $16+t$ bounds the squared Hilbert–Schmidt error. For $v$ use weight one. All three norm errors are below $5\cdot10^{-16}$.

2. On $0\le z\le32$, the functions $\operatorname{Ai}(z)$ and $z^2\operatorname{Ai}(z)$ have polynomials of degree at most 155 with uniform error below $10^{-27}$. Indeed substitute $z=16+8(\zeta+\zeta^{-1})$. On $|\zeta|=2$ we have $\Re z\ge-4$, $|\Im z|\le12$, $|z|\le36$. The preceding bound at $\sigma=3$ is at most $36^2 e^{33}$ for either function. Laurent coefficients at orders $\pm j$ are bounded by $36^2 e^{33}2^{-j}$ by symmetry and Cauchy's formula. Summing the two tails starting at 156 proves the assertion, since each symmetric pair is polynomial in $z$.

3. Gauss–Legendre quadrature with 156 nodes on $[0,16]$ integrates degree 310 exactly. Consequently evaluation multiplied by the square roots of the weights is a unitary identification of polynomials of degree at most 155 in $L^2[0,16]$ with Euclidean space (products have degree at most 310). In this identification a polynomial kernel as above is represented exactly by its weighted samples and vanishes on the orthogonal complement. The sampled vector and matrices for the actual functions therefore represent a vector and two finite-rank operators on the full half-line by lifting and zero extension. Replacing a polynomial by the corresponding function costs at most $16\cdot10^{-27}$ in each of the continuous and discrete Hilbert–Schmidt norms, and less for the vector, by the sum of the weights. The lifted objects $v_N,K_N,B_N$ differ from their targets by less than $10^{-15}$ in the indicated norms including truncation.

4. The script chooses a test vector by midpoint iteration and normalizes it with balls. It checks a Rayleigh quotient $\rho>0.17$ with residual below $10^{-17}$ for $K_N$ and norm bounds $\|K_N\|_{HS}<0.18$, $\|B_N\|_{HS},\|v_N\|<1$. Hence the lifted unit vector has residual below $1.01\cdot10^{-15}$ at $\rho$ for $K$. A spectral point is within that radius. All others have absolute value below $0.061$ by the squared Hilbert–Schmidt bound $(0.18+10^{-15})^2-(0.17-2\cdot10^{-15})^2$. Projection off the top eigenvector thus has norm below $1.01\cdot10^{-15}/(0.17-0.061)$, giving Euclidean distance below $3\cdot10^{-14}$ after choosing sign. This justifies pads $1.1\cdot10^{-15}$ on $\rho$, $3.2\cdot10^{-14}$ on the linear pairing and $6.2\cdot10^{-14}$ on the quadratic pairing by the triangle inequality.

The resulting outward enclosures in [the run](endpoint.txt) imply

$$
 0.1775392210<\sqrt{F(0)}<0.1775392212,\qquad
 -0.122040119<G(0)<-0.122040118,
$$
$$
 -3.93406914<-G(0)/F'(0)<-3.93406913.
$$

In particular the time at budget **exactly** $\sqrt{F(0)}$ is $2-\kappa\varepsilon+O(\varepsilon^{4/3})$ with $3.93406913<\kappa<3.93406914$. Fixing a rounded budget instead generally restores a term of order $\varepsilon^{2/3}$. These intervals concern coefficients, not an explicit remainder at a specified positive diffusivity.
