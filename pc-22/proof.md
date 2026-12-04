# Quantitative parallel-plane hoop bounds for cubic constant-width null-shell cuts

Write $K_a$ for the convex body with support $h(v)=1+a v_z^3$ on the unit sphere. For an axis $n$ making angle $\theta$ to the vertical, let $W(a,\theta)$ be the largest section perimeter perpendicular to $n$, divided by $2\pi$. Set $W_{\rm pl}(a)=\min_\theta W(a,\theta)$. Axial symmetry and reversal of a plane normal reduce the orientation interval to $[0,\pi/2]$. In the shell model $M_{\rm shell}=1/2$. Every such sweep is admissible for the Birkhoff invariant, so
$$
 \beta(g_a)/(4\pi M_{\rm shell})\le W_{\rm pl}(a).
$$
Gibbons's projection estimate gives one for this constant-width family. Dibble and Hoisington's rigidity theorem gives a strict inequality for nonround bodies. We give an explicit deficit and determine the best uniform coefficient for parallel planes to an interval of width $5\times10^{-10}$. [Gibbons, §§2–3](https://arxiv.org/abs/0903.1580) · [Dibble and Hoisington, Theorem 1.2](https://arxiv.org/abs/2606.04112) · [Mars and Soria, §6](https://arxiv.org/abs/1203.2872)

## A uniform bound by hand

Set $c=\cos\theta,\ s=\sin\theta$ and $y=s\cos\phi$. If $u$ is a unit direction in the cutting plane with $u_z=y$, the homogeneous support at $u+\lambda n$ is
$$
 H(\lambda)=\sqrt{1+\lambda^2}+a (y+c\lambda)^3/(1+\lambda^2).
$$
The support of the section at height $t$ equals $\inf_\lambda(H(\lambda)-t\lambda)$ at interior levels. Indeed the support point of $u+\lambda n$ has height $H'(\lambda)$, which increases from the bottom to the top support height. Angular mean of the sectional support is perimeter divided by $2\pi$. In particular $W\le\langle H(\lambda(\phi))\rangle$ for every zero-mean trial multiplier.

Choose $c=1/\sqrt3$, $s=\sqrt{2/3}$, $C=\cos(2\phi)$ and $\lambda=-dC$ with $d=3acs^2/2=a/\sqrt3$. Pairing $\phi$ with $\phi+\pi$ cancels odd powers of $y$. Pairing $C$ with $-C$ then cancels the cubic in $\lambda$ and the constant part of $y^2\lambda$. Consequently
$$
 W\le\left\langle\sqrt{1+d^2C^2}-\frac{d^2C^2}{1+d^2C^2}\right\rangle
 \le 1-a^2/12+a^4/24 .
$$
Use $\sqrt{1+x}\le1+x/2$, $1/(1+x)\ge1-x$ and the moments $\langle C^2\rangle=1/2$, $\langle C^4\rangle=3/8$. The polynomial decreases on $[1/8,1/4]$. The uniform bound is $98177/98304$.

## Reducing the uniform constant to one amplitude

Support linearity gives $K_{(1-b)a+ba'}=(1-b)K_a+bK_{a'}$ for $0\le b\le1$. Fix a normal and two heights. The Minkowski combination of the respective sections is contained in the new section at the combined height. Planar perimeter is monotone under inclusion for convex sets and additive under Minkowski addition. Using maximizing heights proves concavity of $W(a,\theta)$ in $a$. Reflection through the origin exchanges $K_a$ with $K_{-a}$, so $W$ is even and decreases for $a\ge0$. Thus the best *single axis* for the whole amplitude interval has uniform coefficient $W_{\rm pl}(1/8)$.

## A two-sided certificate for the optimal plane width

Fix $a=1/8$. Both principal radii of the support surface are at least $1-2a$, since the coefficients of $a$ are $-2\cos3\vartheta$ and $-2\cos^3\vartheta$. The Hessian of the homogeneous support on a tangential vector is the principal-radius form divided by the norm. Projecting $n$ perpendicular to $u+\lambda n$ gives
$$
 H''(\lambda)\ge (1-2a)(1+\lambda^2)^{-3/2}.
$$
Write $D=H'(0)=3acy^2$, so $0\le D\le 2a/\sqrt3$. The maximizing section has height $t_*$ between the least and greatest $D$, since the derivative of its mean support in $t$ is minus the mean minimizing multiplier. Outside the range of $D$ all multipliers have the same strict sign. On $|\lambda|\le1/4$ the Hessian exceeds $2/3$. Integration from zero to either endpoint bounds the rooted multiplier strictly inside the interval for every $0\le t\le2a/\sqrt3$, because $(2/3)/4>2a/\sqrt3$. All these heights are interior levels since $K_a$ contains the concentric ball of radius $1-a$. The interior maximum has zero mean multiplier. This also proves the exact representation
$$
 W(a,\theta)=\inf_{\langle\lambda\rangle=0,\ |\lambda|\le1/4}\langle H(\lambda)\rangle
 \qquad(a=1/8).
$$
The bound holds for each trial multiplier by the support inequality and is attained using $t_*$.

Let $\bar h_N$ be the mean section supports sampled at $N$ equally spaced azimuths, for even $N$. If $p$ is the section perimeter divided by $2\pi$, then $C_{\min}p\le\bar h_N\le C_{\max}p$, where
$$
 C_{\min}=(\pi/N)\cot(\pi/N),\qquad C_{\max}=(\pi/N)\csc(\pi/N).
$$
To see this, pair opposite samples into widths. Each width is one half of the arclength integral of the absolute projection of the unit tangent on that direction, since a convex boundary traverses the projected interval twice. The finite mean of $|\cos(\phi-\phi_j)|$ has minimum $2\cot(\pi/N)/N$ and maximum $2\csc(\pi/N)/N$, by summing the cosine progression between consecutive sign changes. Integrating these two bounds proves the claim, including for translated sections.

For an upper certificate at fixed $\theta$, use discrete trial multipliers after subtracting their exact discrete mean. This removes the height for every section, so averaging their $H$'s and dividing by $C_{\min}$ is an upper bound. For a lower certificate at an orientation choose a single dyadic trial height in the allowed range. At every sample, evaluate $H(\lambda)-t\lambda-3(H'(\lambda)-t)^2/4$ at a trial $\lambda$. Completing the square using $H''\ge2/3$ between $\lambda$ and the minimizer proves this is a lower bound on sectional support. Divide the average by $C_{\max}$.

Finally all orientations must be covered. For fixed admissible $\lambda(\phi)$ the $\theta$-dependent part of $H$ is $a(\sin\theta\cos\phi+\cos\theta\,\lambda)^3/(1+\lambda^2)$. The second derivative of $\cos^3\theta$ has absolute value at most $3$, so the second derivative of $H$ is bounded above by $3a\sqrt{1+\lambda^2}<1/2$. The infimum representation implies that $W(a,\theta)-\theta^2/4$ is concave. On an interval of length $h$ the smaller endpoint lower bound minus $h^2/16$ bounds $W$ from below. The ball-arithmetic calculation certifies 94 intervals covering $[0,\pi/2]$. A single axis $\theta=0.9506707158$ radians gives the upper endpoint. The result is
$$
 0.9987014248\ \le \sup_{1/8\le a\le1/4}W_{\rm pl}(a)
 \ \le 0.9987014253 .
$$
The upper endpoint applies also to the Birkhoff invariant. The lower endpoint describes parallel-plane sweeps. Floating-point Newton steps select candidates. Each support bound, endpoint inequality, mesh factor and orientation covering decision uses Arb balls. [Enclosure and subdivisions](plane_enclosure.json) · [Certification code](certify_slices.py)

## The registered certificate's own optimum

The official quadratic certificate uses $d=K-1/2$ and the polynomial condition $4d(d-aA)-a^2B^2\ge0$ at $a=1/4$, where $A=3c^2y-y^3,\ B=c^3-3cy^2$. Since $A^2+B^2=(c^2+y^2)^3$, the smallest $K$ allowed by that condition is
$$
 K_{\min}=(5+s|3-4s^2|)/8 .
$$
Indeed $A+(c^2+y^2)^{3/2}$ attains its maximum at an endpoint of $[-s,s]$. The only interior stationary point for $c>0$ is the minimum at $-c/\sqrt3$ when present. The case $c=0$ follows directly.

The continuous certificate optimum maximizes $s^4(1-s^2)/(5+s|3-4s^2|)$. After removing $s^3$, the derivative numerator below the cusp is $12s^5-19s^3-30s^2+9s+20$ and above it is $-(12s^5-19s^3+30s^2+9s-20)$. Exact Sturm counts isolate the unique maximum at $s=0.842881578146527\ldots$. The rational stereographic parameter $5143/9385$ supplies an accepted axis, with $K=K_{\min}$ and a single Bernstein subdivision at zero. The resulting upward-rounded objective is $0.9989990951624433$. Its exact value lies within $10^{-14}$ of the infimum in this certificate class. [Exact computation](certificate.py) · [Official output](check_output.txt)

## Leading distortion near the sphere

For fixed $c$ set $D_0=3c(y^2-s^2/2)$ and retain the definitions of $A,B$ above. The stationary height is $t_*=3acs^2/2+O(a^3)$ by central reflection and stationarity. Expand $\inf_\lambda(H-t\lambda)$ near $\lambda=0$ and then average. The unique maximizer of the height and all optimizing multipliers depend analytically on $a$ near zero by the implicit function theorem, uniformly over the compact set of directions. In detail, through degree four the nonconstant terms before minimization are
$$
 (3acy^2-t)\lambda+\lambda^2/2+a A\lambda^2+aB\lambda^3-\lambda^4/8 .
$$
To order two the multiplier is $-aD_0+2a^2 A D_0$. Its mean is zero through order two, since $A$ is odd in $y$. The unknown cubic height drops out of the fourth-order mean because $\langle D_0\rangle=0$. Odd powers vanish by reflection. Thus
$$
 W(a,\theta)=1-\tfrac9{16}a^2c^2s^4
 -a^4\langle 2A^2D_0^2+BD_0^3+D_0^4/8\rangle +O(a^6).
$$
The leading minimum has $c^2=1/3$, is unique on the acute orientation interval and is nondegenerate; minimizing the analytic even expansion shifts this critical orientation by $O(a^2)$, affecting the value first in order six. Evaluating the displayed even cosine moments at this orientation gives
$$ W_{\rm pl}(a)=1-a^2/12+(77/5184)a^4+O(a^6). $$
The rational moment is evaluated independently in the certificate generator. These results concern this family of shell cuts, already marginally outer trapped in the prescribed model. The general compactness criterion in dynamical, nonspherical collapse remains open.
