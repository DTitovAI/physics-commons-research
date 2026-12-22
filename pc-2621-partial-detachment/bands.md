# An asymmetric surface family, including a partly detached band

Use open shifts $S e_j=e_{j+1}$ with the last vector sent to zero. The box has $N=3m$ columns and $M$ rows, $N,M\to\infty$ at comparable rates. Put
$$
 X=S_N^*+S_N^2,\quad x_* =3/2^{2/3},\quad C=X/x_*,\quad T=C^3,\quad
 F=iT-\tfrac18 T^2(I+C/2).
$$
Write $J_M=S_M+S_M^*$, $P_1=I-S_MS_M^*$. For $1/2\le s\le2$ use
$$
       H=F\otimes I+I\otimes J_M+(sI+T)\otimes P_1.             \tag{7}
$$
This is a translation-invariant finite-range interior with a specified termination. Multiply the truncated shifts in the indicated order even near the two horizontal ends. One can additionally conjugate by $\mathrm{diag}(b^{y-1})$ vertically, e.g. $b=2$. Then even propagating waves have a common skin envelope. The largest horizontal step length of (7) is 14 independent of size. The transverse and horizontal coordinates are coupled at the wall.

## Horizontal labels from the three roots

Define $D_{-2}=D_{-1}=0,\ D_0=1,\ D_j=xD_{j-1}-D_{j-3}$. The vector with entries $D_{j-1}(x)$ satisfies $Xv=xv$ exactly when $D_N(x)=0$, by the recurrence and the right end. The left row is its reversal since $X^t$ is the reversed matrix. For complex $x$ this describes a left row without conjugating the eigenvalue.

For $0<\theta<\pi/3$ set
$$
 r=(2\cos\theta)^{1/3},\quad x=r^4-r^{-2},\quad q=r^{-3}.
$$
Then $x$ decreases strictly from $x_*$ to zero and the three recurrence factors are $r e^{i\theta},r e^{-i\theta},-r^{-2}$. Indeed their sum is $x$, their pair sum is zero and their product is $-1$. From $1/(1-xz+z^3)=\sum_{j\ge0}D_j z^j$ one gets
$$
 \frac{D_N(x)}{r^N}=
 \frac{\sin((N+1)\theta)+q\sin((N+2)\theta)+(-q)^{N+2}\sin\theta}
      {(1+2q\cos\theta+q^2)\sin\theta}.                         \tag{8}
$$
This follows by summing $(-q)^j\sin((N-j+1)\theta)$ for $0\le j\le N$. At $\theta_j=j\pi/(N+2)$, $1\le j\le m$, the sign is $(-1)^{j+1}$ because $q<1$. At $\pi/3$ the sign is $(-1)^m$ by $D_{3m}(0)=(-1)^m$. There is a root in every interval from $\theta_j$ to $\theta_{j+1}$ using $\theta_{m+1}=\pi/3$ for the last endpoint. Write $\omega=e^{2\pi i/3}$. Rotation by $\omega$ preserves the zeros since $D_k(\omega x)=\omega^k D_k(x)$. These $3m$ distinct roots exhaust the degree. Each bracket has just one root, hence can be bisected. The angles on each ray are asymptotically uniform on $[0,\pi/3]$ with interval count discrepancy $O(1)$.

The normalized label $\xi=\omega^a x(\theta)/x_*$ has $u=\xi^3\in[0,1]$. Its two dominant horizontal factors on the open ray have modulus $r$, phases $2\pi a/3\pm\theta$, and the third is $-\omega^a r^{-2}$. Equation (8) keeps this third wave even near the three-ray meeting point. For fixed interior $\theta$ the right profile grows towards the right and the left towards the left. More precisely the normalized right tail a distance $l$ or more from the right is bounded in norm by $C_\theta r^{-l}$ locally uniformly away from the ray endpoints. The numerator estimate follows from (8) with $N$ replaced by $j-1$. For the norm denominator, two consecutive terms near the right cannot both lose the leading sinusoid: the two phases differ by $\theta$, and $q<1$ bounds the third contribution exponentially. Use reversal for the left profile.

## Vertical problem, count and prediction

Diagonalizing $X$ splits (7) into $M$-site chains
$$
 f(\xi) I + J_M+h P_1,\qquad
 f(\xi)=iu-\tfrac18 u^2(1+\xi/2),\qquad h=s+u.
$$
For $J_M+hP_1$ impose $v_0=h v_1,\ v_{M+1}=0$. The oscillatory solutions are $\sin((M+1-y)k)$ with $\sin((M+1)k)=h\sin(Mk)$, eigenvalue $2\cos k$. The single possible upper outlier has profile $\sinh((M+1-y)\kappa)$ and
$$
       \sinh((M+1)\kappa)/\sinh(M\kappa)=h,\qquad \lambda=2\cosh\kappa.
$$
The ratio increases from $1+1/M$ to infinity, by strict increase of $t\coth t$. Thus the outlier exists **strictly** above that threshold. At equality the vector is $M+1-y$ and $\lambda=2$. Interlacing with the free path gives at most one outlier and uniformly dense remaining levels on $[-2,2]$ (mesh $O(1/M)$ in energy). There is no lower outlier since $h>0$. The matrix is a real symmetric irreducible Jacobi matrix, hence diagonalizable with simple levels. Tensor the two profiles and multiply the right by $b^{y-1}$ and left row by $b^{1-y}$ when that gauge is used. For example at $b>h>1$ even a detached right wave can grow away from the termination over most rows. The extra decay after dividing out $b$ and the product of the left and right profiles distinguish that wave.

The exact number of evanescent transverse waves is
$$
 3\#\{j\in[1,m]: u(\theta_j^{\rm root})>1+1/M-s\}.             \tag{9}
$$
Use algebraic equality in this comparison if needed. The finite detachment values are $1+1/M-u_j$. Since $u(\theta)$ decreases strictly from 1 to 0, the fraction relative to $N$ tends to 1 for $s\ge1$, and to $3\theta_s/\pi$ for $1/2\le s<1$, where $u(\theta_s)=1-s$. The count is of order $N$ on both sides. The other $NM-O(N)$ levels are the leading band. For $s>1$, all $N$ detach once $1/M<s-1$.

### Actual loci and gaps

Over all three closed rays the limiting compact bulk set and the limiting closure of detached levels are respectively
$$
 {\cal B}=\bigcup_\xi(f(\xi)+[-2,2]),\qquad
 {\cal S}_s=\{ f(\xi)+h+h^{-1}:h=s+u\ge1\}.                    \tag{10}
$$
For $h>1$ fixed, $\kappa\to\log h$, uniformly away from 1. Indeed the ratio is $e^\kappa(1-e^{-2(M+1)\kappa})/(1-e^{-2M\kappa})$. For $h\ge1+\delta$ the root eventually exceeds $\tfrac12\log(1+\delta)$ by direct substitution and the convergence is exponential. For a finite upper outlier $0<\kappa<\log h$, so sequences with $h\downarrow1$ give the limiting endpoint 2. The brackets (8), interlacing and these estimates give both Hausdorff inclusions in (10), approximating a threshold from the detached side. They give an arbitrary-accuracy procedure without diagonalizing a highly nonnormal matrix. Angular limits concern normalized counts as well: on each ray push forward uniform angle restricted by $h>1$, with weight $1/3$ per ray, for the surface count divided by $N$.

At fixed horizontal label the surface gap is $g(h)=h+h^{-1}-2$ if $h>1$, closing at $s=1-u$. The **global Euclidean distance** is exactly
$$
 \mathrm{dist}({\cal S}_s,{\cal B})=
 \begin{cases}
 0 & s\le1,\\
 (s-1)^2/s & s>1 .
 \end{cases}                                                  \tag{11}
$$
For $s\le1$ a point with $h=1$ gives contact. For $s>1$ the entire bulk has real part at most 2. The increase in $h+h^{-1}$ over $s+s^{-1}$ is $u(1-1/(s(s+u)))\ge u^2/(1+u)\ge u^2/2$, whereas $\Re f\ge-3u^2/16$. The surface has real part at least $s+s^{-1}$, with both extrema at $u=0$ where the imaginary parts vanish. This compares different labels as required for a global gap.

### Why momentum reversal fails

Here $k$ denotes the physical real phase of a dominant propagation factor, as in the [surface momentum prescription](https://arxiv.org/html/2405.03750v3), not a parameter artificially chosen as half a difference. For $s>1$ the greatest surface imaginary part is $1+\sqrt3/32$ only at $u=1,\xi=\omega^2$. Its physical phase tends to $4\pi/3$. No surface point at the reflected $2\pi/3$ has that energy. Compactness gives a failure on an open near-end interval as well. The remaining recurrence factor is subdominant there. To see that a common change of origin cannot fix all arms, the derivative in $u$ of $h+h^{-1}$ is at least $3u/4$ for $s\ge1$ and $0\le u\le1$. The real-part penalty has derivative bounded by $19u/48$. The two nonreal arms alone attain the largest real part at $u=1$, with distinct imaginary parts. Each of these two end energies has just one phase. Reversal about a common centre would have to fix both $2\pi/3$ and $4\pi/3$ on the circle, which is impossible. The [dressed construction](gauge.md) also rules out a constant centre on one open arc.
