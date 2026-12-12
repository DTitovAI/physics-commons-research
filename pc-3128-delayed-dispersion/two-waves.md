# The exact two frequencies at equal diffusivities

PC‑3128 · A finite-resolution refinement of [the sharp inverse law](critical-window.md)

Use the mean diagnostic $H$ and conditional variance $V$ from that note, with $Sc=1$. The following theorem specifies the maximizing modes without running a hull search or using asymptotic notation. It applies to the lifted, force-subtracted shear observable only.

For $x=4\pi^2\nu T|k|^2$ put
$$
 p(x)=e^{-2x}(1-e^{-x})^2,\qquad
 v(x)=\frac{1-(1+2x+2x^2)e^{-2x}}{2x^2},\qquad v(0)=0.
$$
These are $h^2$ and $v$ computed by the integral formulas. Pick two consecutive **distinct** allowed radii in this $x$ variable, $8\le x_0<x_1\le 9x_0/4$. If $p(x_1)\le\eta^2\le p(x_0)$ then the exact answer is
$$
 \mathcal R_\nu(\eta)=
 \lambda_0 v(x_0)+(1-\lambda_0)v(x_1),\quad
 \lambda_0=\frac{\eta^2-p(x_1)}{p(x_0)-p(x_1)}.
 \tag{8}
$$
Use the indicated fractions of the initial energy in two real sines. At any allowed $x\ge8$ a single wave is optimal for $\eta^2=p(x)$, even without the neighbor condition. For fixed $\nu T$ and small enough tolerance such brackets always exist since the axial squares alone have successive ratios tending to one. The result is about Fourier radii. Phases and splitting energy within a radius do not affect the spatial average.

## Supporting lines

For $x\ge4$ both coordinates are decreasing. The curve of $v$ against $p$ is strictly concave there. Indeed with $z=e^{-x}$,
$$
 v'=2z^2-2v/x,\quad v''=6v/x^2-(4+4/x)z^2,\qquad
 \frac{p''}{p'}=-2+\frac{z}{1-z}+\frac{2z}{1-2z}\le-9/5 .
$$
Here $z<1/50$. The inequality $v'<0$ follows from $e^{2x}>1+2x+2x^2+2x^3$, for example by retaining through the fourth degree of the exponential for $x\ge4$. Consequently
$$
 v''-v'p''/p'\le (6/x^2-18/(5x))v+(18/5-4-4/x)z^2<0 .
$$
Division by $(p')^2$ gives concavity. A secant therefore majorizes all the allowed high-frequency points outside its open interval. There are no allowed radii inside. A tangent majorizes the whole branch.

At a tangent point $x\ge8$ the slope $\ell(x)=v'/p'$ and intercept $b(x)=v-\ell(x)p$ satisfy
$$
 \ell(x)\ge \tfrac9{20}e^{2x}/x^3,\qquad b(x)\ge \tfrac{7}{20x^2}.
$$
Indeed $(1+2x+2x^2+2x^3)e^{-2x}$ decreases there and is below $1/50$ at 8 by $e^4>50$. Hence $v\ge0.49/x^2$, $0.9/x^3\le-v'\le1/x^3$. Use $-p'\le2e^{-2x}$ and $p/(-p')=(1-z)/(2(1-2z))\le1$. For the secant the slope $\ell$ is at least $\ell(x_0)$ and at most $\ell(x_1)$ by concavity. The intercept $b$ is at least $b(x_1)$ by evaluation at $x_1$. The tangent case uses $x_0=x_1$. Thus
$$
 \ell>4000,\qquad \ell b\ge \frac{63}{400}\frac{e^{2x_0}}{x_0^5}(4/9)^2>4.
$$
The last bounds follow at 8 using $50^4<e^{16}$ and improve thereafter.

For $0\le x\le1$, $p(x)\ge x^2/36$ since $e<3$ and $1-e^{-x}\ge x/2$. Therefore $v(x)-\ell p(x)\le (2/3)x-\ell x^2/36\le4/\ell<b$. For $1\le x\le4$, $p(x)\ge p(4)>1/4000$ by $50<e^4<60$, so $\ell p(x)>1\ge v(x)$. In particular neither an arbitrarily slow mode nor unused energy can improve the line bound. Summing the inequality against the normalized initial mode energies gives at most $b+\ell\eta^2$. The construction attains it exactly, proving (8).

As an example take $4\pi^2\nu T=1$ in one transverse dimension, $x_0=9$, $x_1=16$, and $\eta^2=(p(9)+p(16))/2$. Exactly equal energies in waves 3 and 4 are optimal. This optimization does not select a velocity-independent datum for the positive milestone of PC‑3128.
