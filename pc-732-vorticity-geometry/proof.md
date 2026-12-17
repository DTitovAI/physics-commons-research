# How much departure from flat fronts and from shears is necessary for sustained double-exponential growth?

## Results

Let $\omega$ be a nonconstant smooth solution of the incompressible two-dimensional Euler vorticity equation on a fixed flat torus with mean-zero vorticity and velocity. Put
$$
 \Omega=\max\omega-\min\omega,\quad G(t)=\|\nabla\omega(t)\|_\infty,\quad
 Y(t)=1+\log(1+R_0G(t)/\Omega).
$$
The oscillation $\Omega$ is constant by transport. Choose a fixed $R_0$ strictly inside the injectivity radius. Work in Euclidean disks up to that radius. Write $\mathcal X(t)=\{x:|\nabla\omega(t,x)|=G(t)\}$.

Use two different defects. For a measurable set $E$ put
$$
 \delta_E(x,r)=\inf_{H}\frac{|(E\triangle H)\cap B_r(x)|}{\pi r^2},
 \qquad
 \beta(x,r)=\frac1\Omega\int_{\min\omega}^{\max\omega}
       \delta_{\{\omega>\lambda\}}(x,r)\,d\lambda .
$$
Here $H$ is any half-plane, with arbitrary offset, allowing a full or empty disk. The direction and offset can change with level, scale, position and time. Independently define
$$
 b(x,r)=\inf_{|e|=1,g}\ \fint_{B_r(x)}
       \frac{|\omega(y)-g(e\cdot(y-x))|}{\Omega}\,dy ,
$$
where $g$ ranges over all bounded measurable profiles in the vorticity range. This permits any number of parallel oscillations in a disk. It requires one direction per disk, in contrast to the separate level fits in $\beta$.

For $d=\beta,b$ write
$$
 J_d(x)=\int_0^{R_0}d(x,r)\frac{dr}{r},\qquad
 J_d^*(t)=\max_{x\in\mathcal X(t)}J_d(x).
$$
Both defects are at most $1/2$ by comparing to constants and at most $2rG/\Omega$ by local oscillation. Their small-scale integrals converge. After rescaling the disk to unit radius both infima are stable in normalized $L^1$ distance of vorticities, using the same range and $\Omega$ (layer cake for $\beta$). This gives continuity of $J_d$ in space and time on finite intervals by domination, and measurability of the maxima by compactness and the closed maximizing graph.

**Theorem.** Write $S=(\nabla u+\nabla u^T)/2$ and use the operator norm. For each $a>1$,
$$
 \|S(x)\|_{\rm op}\le C_a\Omega+K_a\Omega J_\beta(x),\qquad
 K_a=\frac{1+a^2}{2\log a}. \tag{1}
$$
For every $H>0$ there is the additional bound
$$
 \|S(x)\|_{\rm op}\le
 \Omega\left[C(1+H)+\frac{2Y}{\pi H}
             +\frac{e^{2H}}{2H}J_b(x)\right]. \tag{2}
$$
Here $C$ depends only on the torus and $R_0$, and the two spatial estimates require no evolution hypothesis. If $G(t)\ge\exp(\exp(ct))$ for every sufficiently large $t$ with $c>0$, then necessarily
$$
 \begin{split}
 \liminf_{T\to\infty}\frac1T\int_0^T \frac{J_\beta^*}{Y}\,dt
    &\ge\frac{c}{K_a\Omega},\\
 \liminf_{T\to\infty}\frac1T\int_0^T \frac{J_b^*}{Y}\,dt
    &\ge 2H e^{-2H}\left(\frac{c}{\Omega}-\frac{2}{\pi H}\right).
 \end{split}\tag{3}
$$
The second bound is strictly positive for a suitable fixed $H$. The two maximizing points need not be the same. Thus even fits by arbitrarily oscillatory one-coordinate profiles have to fail on a positive fraction of logarithmic scales in time average. Only points attaining the maximum gradient are tested.

In particular, if $0\le p<1$ and $J_\beta^*(t)\le A(t)Y(t)^p$ with $\int_0^T A\,dt=O(1+T)$ for nonnegative $A$, then $\log(1+G(T))=O((1+T)^{1/(1-p)})$. With the same hypothesis on $J_b^*$ one has $\log Y(T)=O(\sqrt{1+T})$. Both preclude sustained growth at the target rate. Neither hypothesis is imposed by the question.

## 1. Angular representation

Set $n_\theta=(\cos\theta,\sin\theta)$, and denote the circular average of $e^{2i\theta}w(x+rn_\theta)$ by $q_w(r)$. Suppress $x$ and time. The localized fundamental solution of the Laplacian is $(2\pi)^{-1}\log|y|$ plus a smooth correction near the center. Away from the center the Hessian of $\log|y|$ has diagonal entries $\mp\cos(2\theta)/r^2$ and off-diagonal entry $-\sin(2\theta)/r^2$. The distributional scalar diagonal term becomes skew after a quarter turn. The symmetric traceless matrix from the remaining kernel has operator norm equal to the modulus of its two scalar coordinates. Hence
$$
 \left|\|S(x)\|_{\rm op}
 -\left|\int_0^{R_0}q_\omega(r)\,\frac{dr}{r}\right|\right|\le C\Omega. \tag{4}
$$
Indeed the localized cutoff away from zero and the rest of the periodic Green kernel give a bounded integral against $|\omega|\le\Omega$. Subtraction of the center value handles the improper integral, with $|q_\omega|\le rG$. The other elementary bound $|q_\omega|\le\Omega/\pi$ follows by optimizing the real part after choosing its phase, since the mean positive part of $\cos(2\theta)$ is $1/\pi$.

## 2. A comparison that permits offsets at every scale

For a set $E$, let $p_E(r)$ denote its disk fraction and $m_E(r)=\min(p_E(r),1-p_E(r))$. Set $q_E=q_{1_E}$. For a straight half-plane at distance $d$ from $x$, if $r>d$ and $w=d/r$, elementary cap integration gives
$$
 m_H(r)=\frac{\arccos w-w\sqrt{1-w^2}}{\pi},\qquad
 |q_H(r)|=\frac{w\sqrt{1-w^2}}{\pi}
          =\frac12\frac{d m_H}{d\log r}.
$$
Below the offset both sides of the derivative identity vanish. A line through the center gives $m_H=1/2$ and $q_H=0$. Reversing the half-plane changes no modulus.

For any $a>1$ this implies the key estimate
$$
 \int_{R/a}^R |q_E(r)|\,\frac{dr}{r}
 \le \frac{m_E(R)-m_E(R/a)}{2}
       +\frac{1+a^2}{2}\delta_E(x,R). \tag{5}
$$
Indeed compare to one half-plane on the outer disk. The circular error integrated over the annulus is bounded by $a^2/(2\pi R^2)$ times its mismatch area there, using the polar Jacobian. Replacing $m_H(R/a)$ costs the same coefficient times the mismatch on the disjoint inner disk, since the minority map is 1-Lipschitz. The outer endpoint costs $1/(2\pi R^2)$ times the whole mismatch area. Take the infimum. The signed difference of minority fractions is essential. Summing unsigned cap errors could charge a fresh constant at each scale to a single displaced front.

Apply layer cake, the triangle inequality and (5) on successive annuli with outer radii $R_j=R_0 e^{-\tau}a^{-j}$, $j\ge0$. The minority terms for the actual sets telescope even though the comparison half-planes change. For every finite number of annuli the total endpoint cost is at most $\Omega/4$. Pass to the limit and average $0\le\tau<\log a$. The average of the defect sum is precisely $J_\beta/\log a$ by partition of logarithmic radii. The omitted top annulus costs at most $\Omega\log a/\pi$. This proves (1) by (4), even bounding the integral of the absolute harmonic.

## 3. Cancellation for arbitrary parallel bands

In the axes of $e$ let $x=0$ and write $y=(y_1,y_2)$. For any profile $g(y_1)$ and annulus $D=\{r_1<|y|<r_2\}$,
$$
 \left|\int_{r_1}^{r_2} q_g(r)\frac{dr}{r}\right|
 =\left|\frac1{2\pi}\int_D g(y_1)
     \partial_2\left(\frac{y_2-i y_1}{|y|^2}\right)dy\right|
 \le \frac{2\Omega}{\pi}. \tag{6}
$$
Rotation only changes the phase. To obtain the bound subtract the midpoint of the range. The integral of the derivative of the kernel alone vanishes on the annulus. Integration along lines parallel to the second axis leaves only the two boundaries. Each costs at most $(\Omega/2)(2\pi)^{-1}\int_0^{2\pi}|\sin\theta|\,d\theta=\Omega/\pi$. This works for bounded measurable $g$ by slicing. Moving the absolute value inside the radial integral would lose this cancellation.

For a full block $[R e^{-H},R]$ compare to the best such profile in $B_R$. The additional cost is at most $\Omega e^{2H} b(x,R)/2$, by the same polar estimate as in (5). Put $L=\log(1+R_0 G/\Omega)=Y-1$. Discard radii below $R_0e^{-L}$ at cost at most $\Omega$ by the gradient bound. Tile $[0,L]$ in negative log radius with full blocks of length $H$ starting at $\tau+jH$, $0\le\tau<H$, $j\ge0$, allowing two uncovered end pieces of total length at most $2H$. At most $L/H$ blocks occur. Average over $\tau$. The sum of outer defects averages to at most $J_b/H$. The end pieces cost at most $2H\Omega/\pi$. This proves (2).

## 4. Time and density

Along characteristics the vorticity gradient solves $\dot w=-(\nabla u)^T w$. Its norm growth is controlled by $S$ alone. Maximizing along the smooth flow on the compact torus gives, almost everywhere,
$$
 Y'\le G'/G\quad\text{when }G'\ge0,\qquad
 Y'\le \max_{x\in\mathcal X(t)}\|S(x)\|_{\rm op}\quad\text{in all cases}.
$$
For instance take maximizers at $t+h$ back to time $t$ and pass to a converging subsequence. The functions are locally Lipschitz. Divide the bounds for $Y'$ by $Y$ and integrate. Under the proposed growth, $\liminf T^{-1}\log Y(T)\ge c$ and $\int_0^\infty dt/Y(t)<\infty$. This gives (3).

More explicitly, on the active interval $0\le \log(R_0/r)\le Y-1$ use scale measure $d\log(R_0/r)/Y$ and, for $\beta$, normalized level measure $d\lambda/\Omega$. Use normalized time measure $dt/T$. At each time choose a maximizing point for the relevant $J_d^*$ among the gradient maximizers (a measurable choice exists by compactness and measurable selection). The discarded tail contributes at most $2/Y$. For either positive right side $m$ in (3), the lower limiting measure of defects at least $m/2$ is at least $m$, using $d\le1/2$ and the same bound on $\delta_E$. This is a joint density conclusion, not a statement at every single time.

For the first upper bound with $A(t)$ integrate $(Y^{1-p})'\le C(1+A)$. For the second, choose $H=\max(1,(1-p)\log Y/4)$ in (2) pointwise. Multiplication of the resulting estimate for $(\log Y)'$ by $\log Y$ gives an upper bound $C_p(1+A)$, since $(\log Y)^2/Y$ is bounded and $Y^{p-1}e^{2H}$ is bounded. Integration gives the claimed square root bound.

## 5. Spatial test and limitation

A smooth periodic field supported inside the coordinate chart can equal $\sin(2\theta)$ on $2\epsilon\le r\le R_0$, with nonnegative radial cutoffs vanishing for $r\le\epsilon$ and outside a slightly larger fixed disk. It is mean zero, has $G$ comparable to $\epsilon^{-1}$, and the central harmonic has fixed phase and magnitude $1/2$ throughout the annulus. Formula (4) gives central strain $\frac12\log(1/\epsilon)+O(1)$. By (1) and by (2) with a sufficiently large fixed $H$, both central defect integrals are of order $\log(1/\epsilon)$. The elementary upper bound follows by splitting at $\Omega/G$. Thus a scale sum of linear logarithmic size can really be needed at a point. This example concerns the spatial estimate. It supplies neither a maximizing trajectory nor sustained Euler growth. The evolution of these defects near maximizing points remains the missing step.
