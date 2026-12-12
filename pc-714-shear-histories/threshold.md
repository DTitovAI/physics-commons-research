# A growth threshold for prediction from initial velocity moments

Companion theorem to [the two histories](proof.md) · PC-714  
Denis Titov (DTitovAI), independent researcher · 12 December 2026 · AI-assisted

## Question and quantifiers

For the layered solutions in the accompanying paper we can give a positive reconstruction theorem and a matching obstruction. The distinction comes from the allowable growth of the large moments of the shear. There is no smallness requirement on the Reynolds number. The reconstruction uses **multipoint initial moments**, including higher orders. It is not a second-order-only closure.

Work in fixed dimensionless coordinates on the torus. Take arbitrary jointly random smooth periodic initial data of the form
$$
 u(0,x,y,z)=(U_0(z),\operatorname{Re}(e^{ix}f_0(z)),0),
 \qquad |f_0(z)|\le1,\qquad M=\|U_0\|_\infty .
$$
The initial functions may be dependent. Put $U_t=P_{\nu t}U_0$. The random first harmonic solves $\partial_t f=\nu(f''-f)-iU_t f$. We use a sequence of real weights $w_j\ge1$ which is nondecreasing and doubling, $w_{2j}\le A w_j$ with $A\ge1$. Assume, for integer $j\ge1$,
$$
 \|1+M\|_{L^j(\mathbb P)}\le L j w_j,\qquad 1\le L<\infty. \tag{6}
$$

**Theorem.** The following criterion is exact for the assertion of controlled prediction throughout this class for **every** finite $L$.

* If $\sum_{j\ge1}1/(j w_j)=\infty$, for any given $L,T$ and target error, finitely many initial moment **orders** suffice for the full covariance, the expected energy spectrum and the mean nonlinear transfer. The bounds below are uniform for times up to $T$ and $\nu\ge0$. They do not require a fitted damping rate. An order means the whole moment tensor as a function of initial positions, with exact data.
* If the sum is finite, for every $T>1$ there is a finite $L$ for which prediction fails even from **all** initial moments together with the entire tensor histories specified in [§1 of the companion](proof.md). The minimax absolute error in the normalized transverse fundamental tends to $1/2$ as $\nu\downarrow0$. This lower bound holds at that same $L$ independently of the smoothing width of the examples.

For $w_j=(\log(e+j))^\theta$, $\theta\ge0$, the dividing value is $\theta=1$, with equality on the reconstruction side. Merely imposing finite moments of all orders leaves the problem on the ambiguous side. The theorem is a uniform statement over laws. It does not diagnose moment determinacy of any individual distribution from a loose upper bound.

## 1. A polynomial approximation with an explicit error

Let $Z_s$ be the backward heat path in [equation (4)](proof.md), with fixed terminal coordinate $z$ and time $t\le T$. Introduce a real parameter $a$ multiplying the shear **only in the passive equation**. Its path formula is
$$
 F(a)=e^{-\nu t}\mathbb E_W\left[f_0(Z_0)e^{-iaX}\right],\qquad
 X=\int_0^t (P_{\nu s}U_0)(Z_s)\,ds,\qquad |X|\le TM.
$$
Here and below $F$ may depend on $t,z$ and the random initial data. Use the norm
$$
 \|V\|_*=\left(\mathbb E[(1+M)|V|^2]\right)^{1/2}.
$$
Write $c_k(a)=F^{(k)}(a)/k!$. The following estimates are uniform in real $a,t,z,\nu$:
$$
 \|c_0(a)\|_*\le B,\qquad
 \|c_k(a)\|_*\le B(D w_k)^k\quad(k\ge1), \tag{7}
$$
where $\sigma=\log_2 A$, $B=\sqrt{3LA^3w_1}$ and $D=3e L A^2 \max(1,T)\,2^{(1+\sigma)/2}$.

Indeed each derivative brings a factor $-iX$, so differentiation and norm continuity follow by dominated convergence from (6). The order $k\ge1$ bound is at most $T^k\|1+M\|_{2k+1}^{k+1/2}/k!$. Use $2k+1\le3k$, $w_{2k+1}\le A^2w_k$, $w_k\le A w_1 k^\sigma$, $k!\ge(k/e)^k$ and $k\le 2^k$ to get (7).

The coefficients at zero are explicit integrals of $(-iX)^k f_0(Z_0)/k!$ against the heat paths, times $e^{-\nu t}$. They are polynomials homogeneous of degree $k$ in $U_0$ and linear in $f_0$. At zero viscosity the paths are constant. For positive viscosity all integrals can equivalently be written using ordinary heat kernels at ordered times.

### Finite continuation procedure

Fix an integer $m\ge1$, put $\eta=1/(16A)$ and $\rho=\eta^2$. Choose $J$ large enough that
$$
 \sum_{j=1}^{J}\frac{\rho}{D w_{2^jm+1}}\ge1,\qquad N=2^Jm. \tag{8}
$$
Such a finite integer exists under divergence. Summing $1/(k w_k)$ over dyadic blocks first gives divergence of $\sum 1/w_{2^j}$, and multiplying the index by at most $m+1$ only shifts the dyadic comparison by a fixed number of places.

Start at $a=0$ retaining $d_k=c_k(0)$ through order $N$. For $n=N,N/2,\ldots,2m$, use $W_n=D w_{n+1}$ and $h=\min(1-a,\rho/W_n)$. Replace the array by
$$
 d'_k=\sum_{l=k}^{n}\binom{l}{k}h^{l-k}d_l,\quad 0\le k\le n/2,
 \qquad a'=a+h .\tag{9}
$$
All updates in (9) use the old array. Stop when $a'=1$ and take the new zeroth entry $P(t,z)$. The sum (8) guarantees termination. The result uses degrees at most $N$ in the initial shear.

For completeness, before a step suppose
$$
 \max_{k\le n}\|d_k-c_k(a)\|_*/W_n^k\le B\eta^n.
$$
This holds initially. After translation and division by $W_{n/2}^k$, the inherited error for $k\le n/2$ is bounded by
$$
 B\eta^n A^{n/2}(1-\rho)^{-n/2-1}.
$$
This follows from $W_n/W_{n/2}\le A$ and the generating function for $\binom{l}{k}$. Taylor's integral remainder for the $k$-th normalized derivative is bounded in these same units by
$$
 B A^{n/2}\binom{n+1}{k}\rho^{n+1-k}
 \le B A^{n/2}2^{n+1}\rho^{n/2+1}.
$$
In units of $B\eta^{n/2}$ the two bounds sum to at most
$$
 2(2A\eta)^{n/2}+2\rho(4A\rho/\eta)^{n/2}<1 ,
$$
using $n\ge2$, $\rho\le1/256$. Thus the invariant propagates down to the last retained order. In particular
$$
 \sup_{t\le T,z}\|P(t,z)-f(t,z)\|_*\le\varepsilon=B\eta^m. \tag{10}
$$
Only finite Taylor expansions with remainder have been used. The power series at zero need not converge at one. The required order can be extremely large. No efficiency in that order or stability against noise in the input moments is asserted.

## 2. Predictions, transfer and conservation of the transfer sum

Insert $P$ in place of $f$ in the velocity, keeping $U_t$ exactly. In each moment below, expand the polynomial and integrate the initial multipoint moments. Indeed $U_0$ is a velocity component and $f_0(z)=2\langle e^{-ix}u_y(0,x,y,z)\rangle_x$. Thus all inputs are initial velocity statistics, with products of degree at most $2N+3$. Fubini is justified by (6). There is no need for individual initial realizations. The construction specifies deterministic functionals of finitely many orders of initial data and known heat kernels.

For an uncentered transverse covariance entry, at equal or unequal times, the error is at most $(2+\varepsilon)\varepsilon$ by (10), Cauchy–Schwarz and $|f|\le1$. An entry with one shear component has error at most $B\varepsilon$ by weighted Cauchy–Schwarz, since $M^2/(1+M)\le M$. Both shear entries together are exact. The same estimates for the means allow centering, or one may include a uniform translation to set means to zero for mean-zero profiles.

For a normalized Fourier coefficient in $z$ write
$$
 E_n=\tfrac14\mathbb E|f_n|^2,\qquad
 J_n=\tfrac12\mathbb E\,\operatorname{Im}(\overline{f_n}(U_t f)_n).
$$
The conjugate wave vectors $(1,0,n)$ and $(-1,0,-n)$ form one energy pair. Its equation is $\dot E_n=-2\nu(1+n^2) E_n+J_n$, directly by the scalar first-harmonic equation. For fixed $n$ the equation passes through the expectation since the right side is bounded in mean by (6). The shear modes are pure heat flow. With tildes denoting the plug-in values from $P$,
$$
 \sum_n|\widetilde E_n-E_n|\le \tfrac14(2+\varepsilon)\varepsilon,
 \qquad
 \sum_n|\widetilde J_n-J_n|\le \tfrac12(2B+\varepsilon)\varepsilon. \tag{11}
$$
Expand each difference as two products, applying Parseval and Cauchy–Schwarz first in the Fourier modes, then in the ensemble. In the energy bound use $\|f\|_2\le1$ for each realization. In the transfer bound use $|U_t|\le M$ and put the weight on both factors. In detail, $\mathbb E[(1+M)\|P-f\|_2^2]\le\varepsilon^2$ and $\mathbb E[M\|f\|_2^2]\le B^2$, so the leading term is proportional to $B\varepsilon$. Both transfer sums vanish exactly because multiplication by the real shear has real quadratic form, also for the polynomial approximation. Applying (11) to any shell set bounds the corresponding net flux error. The plug-in predictions need not satisfy the differential energy equation exactly at finite order.

## 3. Sharpness on the convergent side

Suppose $H=\sum_{j\ge1}1/(j w_j)<\infty$. In the construction of $g$ from [§2 of the companion](proof.md), take as the smoothing bump the law of the sum of independent uniforms on $[-r_j,r_j]$ where
$$
 r_j=(16Hj w_j)^{-1}.
$$
Their radii sum to $1/16$. The Fourier transform of this law is the product of their sinc functions, by almost sure absolute convergence of the sum. For each fixed $k$ the first $k$ factors give decay $O_k((1+|a|)^{-k})$, so Fourier inversion gives a smooth, even, nonnegative probability density supported in the required interval. In particular all the plateaus, boundary flatness and Lipschitz bounds in the companion still hold.

For $R_k=16H k w_k$ the first $k$ factors yield
$$
 |\widehat g(a)|\le \tfrac78\min(1,(R_k/|a|)^k).
$$
Take $k=p+1$ and integrate $|a|^p|\widehat g(a)|^2$ on both sides of $|a|=R_{p+1}$. Each positive half-line piece is bounded by $R_{p+1}^{p+1}/(p+1)$. Since the density normalization is bounded below and $w_{p+1}\le A w_p\le A^2 w_1 p^\sigma$, the $p$-th root is bounded by $C p w_p$, where $C$ is finite and independent of $p,\delta,\nu$. The extra factor $R_{p+1}^{1/p}$ is bounded by polynomial growth. Scaling the amplitude by $1/b$ only changes this constant by a fixed factor depending on $T$. The initial shear magnitude is at most the absolute amplitude. Minkowski's inequality now gives (6) with a common finite $L$ for both ensembles and all $\delta$. The companion theorem proves the claimed failure at that $L$.

## 4. Many harmonics in the passive velocity

The positive conclusion is not tied to a single harmonic. Take $u=(U_t(z),V(t,x,z),0)$ with any smooth random real $V_0$, $|V_0|\le1$, $\|\partial_x V_0\|_{L^2_{x,z}}\le H_0$ almost surely. Average over an additional uniform translation as in the companion. For integer $k$ the $x$-Fourier coefficient $v_k(t,z)$ solves
$$
 \partial_t v_k=\nu(\partial_z^2-k^2)v_k-ikU_t v_k.
$$
Its $L^2_z$ norm cannot increase by the real part of the energy identity. The mode $k=0$ and the shear are exact heat flows. For $1\le |k|\le K$ apply (7)–(10) with $T$ in the choice of $D$ replaced by $KT$. This works because the modulus of the initial coefficient is at most one, $X$ is multiplied by $k$, and heat killing is $e^{-\nu k^2t}$. All approximations still use initial moments of orders at most $2N+3$.

Count **both** signs of the full Fourier index $(k,n)$, so the kinetic energy and transfer entries are $\mathbb E|v_{k,n}|^2/2$ and $k\mathbb E\operatorname{Im}(\overline{v_{k,n}}(U_tv_k)_n)$ respectively. On the retained nonzero modes the summed absolute errors are bounded by
$$
 K(2+\varepsilon)\varepsilon,\qquad
 K(K+1)(2B+\varepsilon)\varepsilon
$$
by the same estimates as (11). On $|k|>K$, discarding the modes costs at most
$$
 \frac{H_0^2}{2(K+1)^2},\qquad
 \frac{B^2 H_0^2}{K+1}
$$
in the two respective norms. Indeed $\sum_k k^2\|v_k(t)\|_2^2\le H_0^2$ per realization. The sum over $n$ of absolute transfers at fixed $k$ is bounded by $|k|\mathbb E[M\|v_k(t)\|_2^2]$. For two-time homogeneous covariances the translation retains only paired opposite Fourier modes. Cauchy–Schwarz at the two times bounds the omitted transverse covariance by $H_0^2/(K+1)^2$ uniformly in separation. The retained transverse covariance has error at most $2K(2+\varepsilon)\varepsilon$ and shear cross correlations involve only $k=0$. Thus one first fixes a finite $K$, then chooses $m$ and $N$ for the desired error. The two histories proving failure in §3 already satisfy these hypotheses with $H_0=1$.

## 5. Scope and references

This is an application of the classical Carleman and Denjoy–Carleman distinction to both sides of a specific Navier–Stokes observation problem. See [Koehler and Wu, constructive approximation under Carleman's condition](https://arxiv.org/abs/2512.04371), especially §4, and [Nazarov, Sodin and Volberg, quantitative quasianalyticity](https://arxiv.org/abs/math/0208233). We claim no priority for polynomial approximation from controlled moments, for the growth test in quasianalyticity, or for the infinite convolution construction. The finite procedure and the two ensembles above give the actual dynamical implications used here. They establish a classification within layered flows, including rigorous control of the transfer, with no implication that all turbulent flows admit this reduction.
