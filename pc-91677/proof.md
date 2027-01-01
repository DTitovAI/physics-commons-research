# The quadratic limit for conjugating an unknown qubit gate

Denis Titov · [PC-91677](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91677)

## 1. Answer

Use the deterministic encoder, $k$ parallel queries to $U\in SU(2)$, arbitrary finite memory, decoder and Haar-averaged global normalized Choi fidelity $F(k,\ell)$ of the question. The target is $\overline U^{\otimes\ell}$. Write $B$ for the closed unit ball in $\mathbb R^3$ and $g_c$ for the density of $N(0,c I_3)$. Define

$$
\rho_c(x)=4\pi x^2g_c(x e_1)=\sqrt{2/\pi}\,c^{-3/2}x^2 e^{-x^2/(2c)},\qquad
K(x,y)=\left[\frac{1-(x-y)^2}{4xy}\right]_0^1
$$

for positive radii, with clipping to $[0,1]$. If $xy=0$ use $\mathbf1_{x+y\le1}$. For a probability law $\mu$ on $[0,\infty)$ let $q_\mu(x)=\int K(x,y)\,d\mu(y)$.

**Theorem.** For every $0<c<\infty$ and every sequence $\ell/k^2\to c$,

$$
\lim_{k\to\infty} F(k,\ell)=
L(c)=\left(\max_{\mu}\int_0^\infty \rho_c(x)\sqrt{q_\mu(x)}\,dx\right)^2. \tag{1}
$$

This includes the floor in the question. The optimizer is unique and has unbounded support. Section 4 gives finite sums and a certified error tending to zero for every $c$. For example,

$$
0.0940114060\le L(1)\le 0.0940123205 .
$$

With $P_c=\int_0^1\rho_c(x)\,dx=\operatorname{erf}(1/\sqrt{2c})-\sqrt{2/(\pi c)}e^{-1/(2c)}$,

$$
P_c^2<L(c)<\min\{P_c,\ 1/(6\sqrt{\pi}\,c^{3/2})\},
\qquad L(c)\sim 1/(6\sqrt{\pi}\,c^{3/2})\quad(c\to\infty).
\tag{2}
$$

The finite optimum is taken from Adhikari, Quintino and Studziński, [Optimal quantum circuits for multi-copy unitary complex conjugation](https://arxiv.org/abs/2612.18264), Theorem 8, (37)–(38). Their Propositions 14–15 bound the critical limits between $P_c^2$ and the error function above. We derive the limiting value using the exact angular interpretation of their entire simplex.

## 2. The kernel already occurs at finite size

For $n$ qubits denote the doubled spin by $j=n,n-2,\ldots\ge0$. The partition is $((n+j)/2,(n-j)/2)$, the unitary dimension is $j+1$, and the multiplicity is

$$
f_j(n)=\binom{n}{(n-j)/2}-\binom{n}{(n-j)/2-1}.
$$

Indeed, subtract counts of consecutive nonnegative weights, since a spin contributes once at each weight in its range. Use zero for a negative lower binomial index. Put $n=\ell$ and $w_j=(j+1)f_j(n)/2^n$, so $\sum_j w_j=1$.

Let $h$ denote the coupled doubled spin of $k+n$ qubits and $a$ the query doubled spin of $k$. By the two-row tensor rule the coefficient for $h$ is one precisely for $|j-h|\le a\le j+h$ with the required parity, and zero otherwise. This follows also by multiplying the characters $z^j+z^{j-2}+\cdots+z^{-j}$ and its analogue for $a$, then grouping by highest weight. Total degree fixes the determinant power. In particular $|j-h|,j+h,k$ have the same parity. The cited theorem, with $D=2^n$, reads

$$
\sqrt{F(k,n)}
=\max_{p_h\ge0,\ \sum p_h=1}
\sum_j\sqrt{\sum_h p_h\frac{f_j(n)^2(j+1)}{D^2(h+1)}
\sum_{a=|j-h|,\ \mathrm{step}\, 2}^{\min(j+h,k)}(a+1)}.
$$

It supplies both the converse and deterministic attainability for the allowed memory model. The inner sum is $[(\min(j+h,k)+2)^2-(j-h)^2]_+/4$, including the empty case. Divide by $(j+1)(h+1)$ and set

$$
 x_j=(j+1)/(k+2),\qquad y_h=(h+1)/(k+2).
$$

The quotient is exactly $K(x_j,y_h)$. Thus the finite objective for the square root is $\mathbb E\sqrt{q_\mu(X_k)}$, where $\Pr(X_k=x_j)=w_j$ and $\mu$ ranges over laws on the $y_h$ grid. In three dimensions $K(x,y)$ is the fraction of directions $\theta$ on the unit sphere with $|x e_1-y\theta|\le1$, by uniformity of the direction cosine. If $\sigma_\mu$ is the law of a uniform direction with independent radius of law $\mu$, then
$q_\mu(|z|)=(\mathbf1_B*\sigma_\mu)(z)$. This explains the dimension three and keeps all sectors.

## 3. Interchanging the optimum and the limit

The masses are

$$
w_j=\frac{2(j+1)^2}{n+j+2}\,2^{-n}\binom{n}{(n-j)/2}.
$$

On bounded $x_j$ the binomial probability is $\sqrt{2/(\pi n)}\,e^{-j^2/(2n)}(1+o(1))$ uniformly by Stirling's formula. Dividing $w_j$ by mesh $2/(k+2)$ gives $\rho_c(x_j)+o(1)$ uniformly there. Normalization and $\int \rho_c=1$ then control the tail. The CDFs converge uniformly since the limiting CDF is continuous (partition a large compact interval into small probability increments). Denote their sup distance by $D_k$.

Couple $X_k$ and $X\sim\rho_c$ by the same uniform quantile. For each $y$ the function $x\mapsto K(x,y)$ has interval superlevel sets. Indeed for $y>0$ the unclipped function is $1/2+(1-y^2)/(4xy)-x/(4y)$ and the case $y=0$ is a step. For any interval the two quantile events have symmetric difference at most $2D_k$ in probability, using one-sided CDFs at endpoints. Integrate the superlevel indicators to get $\mathbb E|K(X_k,y)-K(X,y)|\le2D_k$. By integration and the square-root inequality,

$$
\sup_\mu|\mathbb E\sqrt{q_\mu(X_k)}-J_c(\mu)|\le\sqrt{2D_k},
\qquad J_c(\mu)=\mathbb E\sqrt{q_\mu(X)}. \tag{3}
$$

This includes measures depending on $k$, even near the jump at $(1,0)$.

Compactify the radius by adding $\infty$ with kernel zero. For almost every $x$ the kernel is continuous in this compactified variable. Thus $J_c$ is continuous for weak convergence by dominated convergence. A maximum exists, is positive, and cannot put mass at infinity, since renormalizing the finite part would improve it. The finite grids have mesh $2/(k+2)$, first point at most that mesh and last point tending to infinity. Rounding a maximizing law to the nearest grid point, clipping to the ends, converges weakly to it. This gives the lower limit in (1) by (3), and dropping the grid restriction gives the upper limit.

Two maximizers must have the same $q$ almost everywhere by strict concavity of the square root and positivity of $\rho_c$ away from zero. Radial extension gives equality of convolutions almost everywhere. The multiplier
$\widehat{\mathbf1_B}(\xi)=4\pi(\sin r-r\cos r)/r^3$, $r=|\xi|$, follows by radial integration, with the continuous value at zero. It is nonzero on a dense set. Continuity and uniqueness of Fourier transforms of finite measures imply equality of the laws. In particular all optimizing grid laws converge weakly to this law by compactness and (3). A law supported in $[0,T]$ cannot maximize. Mix in mass $\epsilon$ at $T+3$. The new contribution on a fresh interval is a positive constant times $\sqrt{\epsilon}$, while the previous integral loses at most a fraction $1-\sqrt{1-\epsilon}$ of its value. This also proves the strict lower bound in (2) by comparison with the atom at zero.

## 4. A finite evaluation formula with explicit error

Here is one slow but elementary prescription dispensing with optimization over measures. Pick $R>1$. Partition $[0,R]$ into intervals each of $\rho_c$-mass $b_i\le\delta$, with representatives $x_i>0$. Take an $\eta$-net $y_1,\dots,y_m$ of $[0,R+1]$ including zero and a positive integer $N$. Compute the finite number

$$
A=\max_{\substack{n_1+\cdots+n_m=N\\n_j\in\mathbb Z_{\ge0}}}
\sum_i b_i\sqrt{\sum_{j=1}^m(n_j/N)K(x_i,y_j)} .
$$

Then

$$
 A-\sqrt{2\delta}\ \le\ \sqrt{L(c)}
\ \le\ A+\Pr(X>R)+\sqrt{2\delta}
 +\sqrt{2\pi\|g_c\|_\infty\,\eta}+\sqrt{2m/N}. \tag{4}
$$

For the upper bound first truncate the integral. Centers above $R+1$ contribute zero inside and may be moved to zero. Moving each center by distance at most $\eta$ along its own ray changes the convolution in $L^1(g_c)$ by at most $2\pi\|g_c\|_\infty\eta$. Indeed each line parallel to the translation meets the two balls in intervals whose symmetric difference has length at most $2\eta$, over a disk of area $\pi$. Round the masses down in multiples of $1/N$ and assign the remainder to one point, with total absolute change at most $2m/N$. For quadrature, replacing $X$ in each cell by its representative changes each interval probability on $[0,R]$ by at most $2\delta$, so the superlevel argument of (3) applies again. Each integrated kernel error costs at most its square root. For the lower bound use the maximizing finite vector itself, discarding only a nonnegative tail. For instance take $R=n+1,\delta=\eta=1/n,N=mn^2$ and let $n$ grow. Thus (1) specifies the answer to any desired accuracy without taking larger quantum circuits.

## 5. Bounds and the large-$c$ constant

By Jensen, $J_c^2\le\int g_c(z)q_\mu(|z|)\,dz$. This last quantity averages Gaussian masses of unit balls. Each translated ball with nonzero center has strictly smaller mass than the centered ball, by comparing the parts exchanged across radius one. The maximizing law has unbounded support, so $L(c)<P_c$.

Write $V=|B|=4\pi/3$, $a(z)=\sqrt{q_\mu(|z|)/V}$ and $b(z)=g_c(z)/\|g_c\|_2$. Both have norm one in $L^2(\mathbb R^3)$. Consequently

$$
J_c^2=V\|g_c\|_2^2\langle a,b\rangle^2,\qquad
V\|g_c\|_2^2=1/(6\sqrt{\pi}c^{3/2}).
$$

Equality in Cauchy would give $a^2=b^2$, impossible because the Fourier transform on the left vanishes on a sphere where the Gaussian transform is positive. In the other direction choose $\sigma_\mu$ of density $b^2$. Then $a$ is the root mean square of translates of $b$ by uniform points of $B$. Bounding it below by their mean gives

$$
\langle a,b\rangle\ge V^{-1}\int_B e^{-|z|^2/(4c)}\,dz
$$

by Gaussian integration. This proves (2).

## 6. A rational enclosure at $c=1$

The following certificate uses neither finite-$k$ extrapolation nor any guarantee from a numerical optimizer. See [check.py](check.py), [integer weights](weights.json) and [output](check.txt).

**Lower bound.** Normalize the given nonnegative integer weights on $y=j/20$, $0\le j\le120$. Subdivide $[0,6]$ in steps of $1/2000$. On each open cell $xq_\mu(x)$ is concave, since for each center the possible expressions are zero, $x$ or $(1-(x-y)^2)/(4y)$ and all switch points are grid points. Hence $f(x)=x^{3/2} e^{-x^2/2}\sqrt{xq_\mu(x)}$ is log-concave there. Its integral on $[u,v]$ is at least $(v-u)\sqrt{f(u+)f(v-)}$ by log-linear interpolation and Jensen, trivially also for zero endpoints. Use one-sided values for the atom at zero. Sum, square, multiply by $2/\pi$. Discarding $x>6$ is safe.

**Upper bound.** Let $\omega$ be a positive zero of $\sin r-r\cos r$ between $4.493409$ and $4.493410$. Put $s(z)=\sin(\omega|z|)/(\omega|z|)$ with value one at zero. This is the spherical average of the corresponding plane waves, so $\int a^2s=0$. The density $b^2$ is Gaussian of covariance $I_3/2$. Its transform and the uniform direction cosine give

$$
\int b^2s=e^{-\omega^2/4},\qquad
\int b^2s^2=\tfrac12\int_{-1}^1 e^{-\omega^2(1+v)/2}dv
=(1-e^{-\omega^2})/\omega^2 .
$$

Also $s\ge-1/4$ by $\sin r\ge \pi-r$ on $[\pi,4]$ and $|\sin r|\le1$ beyond. With $t=63/1000$, weighted Cauchy yields

$$
\langle a,b\rangle^2\le\int a^2(1+ts)\int\frac{b^2}{1+ts}
\le 1-t e^{-\omega^2/4}+\frac{t^2}{(1-t/4)\omega^2}.
$$

Use the multiplier $1/(6\sqrt{\pi})$. The code encloses $\pi$ by Machin's arctangent identity with alternating remainders, brackets the zero by degree-40 Taylor bounds, and rounds all positive lower-bound factors down. For exponentials $e^{-u}$ at nonnegative $u$ a Taylor polynomial of odd degree is a lower bound by the signed remainder. The finite spin tests are separate consistency checks.

The result concerns the stated parallel deterministic global fidelity. No claim about diamond distance, sequential strategies or general dimension is needed.
