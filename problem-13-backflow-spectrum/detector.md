# Companion estimates for time resolution and momentum concentration

Consider a free nonrelativistic particle of mass $m$ on the line, with normalized wave function supported on positive momenta. The probability current $j(t)$ is measured at the origin. An arbitrary observation point is obtained by a unitary phase change of the momentum wave function.

## A sharp threshold for Lorentzian temporal averaging

Let $p^2/(2m)\ge E_0>0$ on the support of the state, and let $w_\tau(t)=\tau/[\pi(t^2+\tau^2)]$, where $\tau>0$ is its half-width at half maximum. Then

$$
(w_\tau*j)(t)\ge0 \quad\text{for every such state and every }t
\quad\Longleftrightarrow\quad
z=\tau E_0/\hbar\ge z_*.
$$

The threshold is the unique positive root of

$$
(1/2-\nu-z)K_\nu(z)-zK_{1-\nu}(z)=0,\qquad \nu=\sqrt3/4.
$$

Here $K_\nu$ denotes the decaying modified Bessel function. With outward rounding,

$$
0.02795064597634911670<z_*<0.02795064597634911672.
$$

**Current in the energy variable.** Write $p=\sqrt{2mE}$, $g(E)=\sqrt{m/p}\,\psi(p)$, $s(E)=\sqrt p$, and let $\mathcal F$ be the Fourier transform from energy to time with kernel $e^{-iEt/\hbar}/\sqrt{2\pi\hbar}$. The functions in energy are extended by zero outside the support. For smooth compact data, direct substitution into the Schrödinger current gives

$$
j(t)=\operatorname{Re}\big[\overline{\mathcal F(s^{-1}g)(t)}\,\mathcal F(sg)(t)\big].
$$

The Fourier multiplier of convolution by $w_\tau$ is $e^{-\tau|\omega|}$. Time translation thus enters only through unitary conjugation. At zero time, with $x=E/E_0$ and $G(x)=\sqrt{E_0}g(E_0x)$, the averaged current is $E_0/(2\pi\hbar)$ times the quadratic form of

$$
K_z(x,y)=e^{-z|x-y|}\cosh\!\big(\tfrac14\log(x/y)\big),\qquad x,y\ge1 .
$$

The ratio of the larger coordinate to the smaller is at most $1+|x-y|$. Schur's test therefore gives a bounded operator for every $z>0$, which defines the averaged current for all $L^2$ data above the cutoff.

**A half-line quadratic form.** Let $T$ have kernel $e^{-z|x-y|}$ on the same half-line, and let $D(x)=\sqrt{x}$. For a smooth compact test $G$, set $f=D^{-1/2}G$, $u=Tf$ and $v=D^{1/2}u$. Symmetrizing the kernel gives $\langle G,K_zG\rangle=\operatorname{Re}\int D\overline f u$. The convolution satisfies $-u''+z^2u=2zf$, $u'(1)=zu(1)$. Integrating by parts yields

$$
\begin{aligned}
2z\langle G,K_zG\rangle&=\int_1^\infty
  \left(D|u'|^2+D'\operatorname{Re}(\bar u u')+z^2D|u|^2\right)\,dx+z|u(1)|^2\\
&= Q_z[v]
=\int_1^\infty\left(|v'|^2+
   \left(z^2-\frac{1}{16x^2}\right)|v|^2\right)\,dx+z|v(1)|^2 .
\end{aligned}
$$

The second equality follows by substituting $u=D^{-1/2}v$. Testing $Q_z$ on all of $H^1([1,\infty))$ is equivalent to testing positivity of $K_z$. Indeed, every smooth compact $v$ with $v'(1)=(z+1/4)v(1)$ comes from the square-integrable input $G=D^{1/2}(-u''+z^2u)/(2z)$, by uniqueness for the decaying Robin boundary problem. These $v$'s are dense in $H^1$. To impose the derivative on any smooth compact test, add a multiple of $(x-1)\chi((x-1)/\epsilon)$, with $\chi$ smooth, compactly supported and equal to one near zero. The correction costs $O(\sqrt\epsilon)$ in $H^1$. The converse follows from the form identity on a dense set of $G$ and boundedness of the kernel.

**Sign and uniqueness.** The positive solution $v_z(x)=\sqrt{x}\,K_\nu(zx)$ decays exponentially and satisfies $-v_z''+(z^2-1/(16x^2))v_z=0$. For compact tests,

$$
Q_z[v]=\int_1^\infty v_z^2 |(v/v_z)'|^2\,dx
+ \left(z-\frac{v_z'(1)}{v_z(1)}\right)|v(1)|^2 .
$$

Consequently, the condition on the boundary coefficient is sufficient. It is necessary by taking $v=v_z$, or its smooth cutoff approximations, and using the density above. In particular every $0<z<z_*$ gives a normalizable input with strictly negative averaged current. Equality of the boundary coefficient is included on the nonnegative side.

To see there is just one crossing, $-v_z'(1)/v_z(1)$ equals the infimum of the bulk integral in $Q_z$ with $v(1)=1$, attained by $v_z/v_z(1)$. This follows from the same square completion. That infimum is nondecreasing as $z$ increases. Adding $z$ makes the continuous boundary coefficient strictly increasing. Its limit at $0^+$ is $-1/2+\nu<0$ by the small-argument $K_\nu$ asymptotics. At $z=1/4$ the bulk integrand has nonnegative potential and the boundary coefficient is positive. The derivative recurrence $K_\nu'=-K_{1-\nu}-(\nu/z)K_\nu$ gives the stated scalar equation. [Modified Bessel equation](https://dlmf.nist.gov/10.25) · [derivative identities](https://dlmf.nist.gov/10.29) · [limiting forms](https://dlmf.nist.gov/10.30)

**An explicit witness.** At $z=27/1000$, take disjoint energy intervals of width $w=10^{-6}$ in $x$, starting at $1,5/3,11/4,14/3,31/4,13,43/2,36$. On them set $G$ proportional to $100,-38,-26,-17,-11,-7,-4,-3$, respectively, and set it to zero elsewhere. The normalization divisor is $\sqrt{12604w}$. Evaluating the kernel with argument intervals enclosing the full boxes, including their diagonals, bounds $\langle G,K_zG\rangle$ strictly below zero. The same short program encloses both Bessel signs at the rational endpoints of the root bracket. [Interval computation](verify.py) · [Output](verification.json)

## Backflow in a sharp time interval

For a normalized state with finite $\langle p\rangle$ and $\langle p^{-1}\rangle$, Plancherel and Cauchy–Schwarz applied to the current formula give

$$
\int_{\mathbb R} j(t)\,dt=1,\qquad
\int_{\mathbb R}|j(t)|\,dt\le\sqrt{\langle p\rangle\langle p^{-1}\rangle}.
$$

It follows that the total negative part $\int (-j)_+\,dt$, and hence the backwards transfer in *any* observation interval, is at most $(\sqrt{\langle p\rangle\langle p^{-1}\rangle}-1)/2$. The two Fourier transforms are in $L^2$ under these moment hypotheses, so the product is in $L^1$. For support in $[a,b]$ with $a>0$, average $p+ab/p\le a+b$ and use AM–GM on the two resulting expectations. This gives

$$
-\int_I j(t)\,dt\le b(r)=\frac{r+1}{4\sqrt r}-\frac12,\qquad r=b/a .
$$

For $r=2$, $b(2)=0.03033008588991064\ldots$. The inequality holds also for the accumulated negative part across all time windows.

**A constraint on unrestricted trial states.** Write $D_I$ for the backward-transfer operator on the positive-momentum space. By the continuity equation it is the compression of the difference of the two positive-position projections in the Heisenberg picture at the endpoints of $I$. In particular $D_I\ge-1$. Suppose $D_I\le U$ universally for sharp intervals, and $d=\langle D_I\rangle>b(r)$ for a normalized trial state. In *every* momentum interval $[a,ra]$ its outside probability $\delta$ satisfies

$$
\delta\ \ge\
\left(\frac{\sqrt{(1+d)(U-b(r))}-\sqrt{(U-d)(1+b(r))}}{1+U}\right)^2 .
$$

For a proof, if $\delta<1$, project the state onto the band and normalize it. The overlap of the two states is $\sqrt{1-\delta}$. Insert $M=(1+D_I)/(1+U)$ and $1-M$ into the overlap and bound the two terms separately by Cauchy–Schwarz. For $a_1=(1+d)/(1+U)$ and $a_2\le(1+b(r))/(1+U)$, the resulting bound is $\sqrt{a_1 a_2}+\sqrt{(1-a_1)(1-a_2)}$. It increases with $a_2<a_1$. Squaring its complementary sine yields the displayed inequality. The case $\delta=1$ is automatic. No moment condition is needed on the original state here, as $D_I$ is bounded and its projected state is band-limited.

For illustration, use the published benchmark comparator $U=0.0725$. At backwards transfer of at least 0.03845, more than 0.00041924 of the probability must lie outside every factor-two momentum band. This is an implication, with the stated $U$ as input, and does not require an assumption about attainment of the Bracken–Melloy constant. [Trillo, Le and Navascués](https://arxiv.org/html/2209.00725)

## Relation to Problem 13

Problem 13 asks for a smaller universal upper bound for *unrestricted* sharp-interval backflow. The momentum-band bound and the outside-mass condition apply to that observable. The exact resolution threshold concerns a Lorentzian time response and a positive energy floor. Its Fourier multiplier has a cusp at zero, so the analytic continuation argument for a sharp time window or a Gaussian in the main theorem does not apply. Previous measurement models of backflow and positive arrival-time kernels address related observables. [Main spectral theorem](proof.md) · [Problem 13](https://openrsi.foundation/openrsi-physics/#task-quantum-backflow-bound-v2) · [Yearsley et al.](https://arxiv.org/abs/1202.1783) · [Marchewka](https://arxiv.org/abs/2609.08458)
