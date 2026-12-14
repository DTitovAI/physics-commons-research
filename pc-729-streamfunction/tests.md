# Nontrivial manufactured flows for checking the current identity

[exact_family.py](exact_family.py) checks the hardest sign in (3)–(7) of [the proof](proof.md). Guessing the temperature directly avoids using a solver with a residual of unknown sign. In this note only, $s$ parametrizes temperature levels. Derivatives of pulled-back expressions use $(x,s)$ unless indicated otherwise.

## The family

Let $k=2\pi m$ for a positive integer $m$ and put
$$
 r(s)=d\,[1-(4s-2)^2]_+^6,\quad
 Y(x,s)=s+r(s)\cos(kx),\quad A=Y_x,\quad B=Y_s .
$$
The two choices $d=0.025,0.0625$ have
$\max|r'|=48d(10/11)^5/\sqrt{11}<0.57$. Thus $y=Y(x,s)$ is an invertible change of height that fixes neighborhoods of the two walls. Define
$$
 G=\frac{1+A^2}{B},\qquad
 K(s)=\int_0^1 G(x,s)\,dx=\frac1D+\frac{k^2r^2}{1+D},
 \qquad D=\sqrt{1-(r')^2}.
$$
For $b=r'$ use the average $1/\sqrt{1-b^2}$ of $1/(1+b\cos\theta)$, obtained by the tangent half-angle substitution. Dividing the polynomial $1-\cos^2\theta$ by $1+b\cos\theta$ then gives average $1/(1+D)$ for the sine-squared term, including $b=0$ by continuity.

Set $J=(\int_0^1 K^{-1}ds)^{-1}$ and $f'=J/K$, $f(0)=0$. Write $T(x,Y)=1-f(s)$ and $\Phi(x,s)=\psi(x,Y)$. The derivatives at fixed physical height and at fixed horizontal position are respectively $\partial_x-(A/B)\partial_s$ and $B^{-1}\partial_s$. Therefore the two sides of the steady equation, multiplied by the Jacobian, are
$$
 B\Delta T=\partial_x(f'A)-\partial_s(f'G),\qquad
 B u\cdot\nabla T=-f'\partial_x\Phi.
$$
Select the periodic primitive of
$$
 \partial_x\Phi=G_s-(K'/K)G-A_x.
$$
Its right side has zero horizontal mean at every $s$. Choose the primitive with mean $b_0s^2(3-2s)$, allowing a nonzero horizontal throughflow. It gives no slip at both walls because the oscillatory part vanishes near them and the derivative of the mean vanishes at the endpoints. We have thus produced exact solutions of sufficient classical regularity for the identities. The polynomial joins have finite smoothness. The examples are not posited to be optimal. Moreover $\int|\nabla T|^2=\int f'^2K\,ds=J$, and the wall flux is the same since $K=1$ there.

## Checks

The implementation uses a periodic Fourier primitive per wavelength, centered differences of step $2\cdot10^{-6}$ for $\Phi_s$ and Gaussian quadrature in $s$, split at $\delta,1/4,3/4$. The interface $y=\delta<1/4$ is flat there. Physical derivatives of $\psi$ are reconstructed before evaluating $\beta$. The grid pair denotes horizontal samples per wavelength and quadrature order per subinterval. The program checks the slope mean, gradient and primitive bounds, energy and the signed balance
$$
 JL=\int\nabla T\cdot\nabla\beta-\int H\,\partial_xT .
$$
The parameter grid uses $m=1,3,8$, two amplitudes, $b_0=0,1.75,-0.8$, and $(\delta,a)=(1/16,4),(1/64,12)$. The fourth reported diagnostic after the heat range and two errors is the maximum absolute horizontal contribution relative to $JL$, to detect a vacuous sign test. It reaches about a tenth. The [stored output](exact_family.txt) is floating-point evidence on 36 cases at two resolutions. It supplies no error certificate for the general bound.

## Supplementary Lean scope

The [Lean source](Wall.lean) checks scalar differentiations, cancellation, elementary inequalities and the final exponent arithmetic. In the closing lemmas $q=\sqrt J$, $s=\sqrt L$, $d=\sqrt I$, $\mathrm{wall}=\sqrt{\delta^{-1}-1}$ and $a^3s=P$. The cubed form is $J^3L^4\le49^3 P^2$. For the strict ratio lemma take $Y=J$, $R=P^{2/3}$ and any tolerance $e>0$. The integral identities, the PDE, the asymptotic use of the lower construction and the time-dependent application are written mathematics.

## Isolating the wall estimate

The first family changes little near the walls. To stress (4) directly, [wall_check.py](wall_check.py) instead localizes the velocity to $y<h$ with $h=1/n$ and $n$ an integer. For $s=y/h$ on this strip use
$$
 \psi=a\sqrt h\left[c\,s^2(3-2s)+16d\,s^2(1-s)^2\cos(2\pi n x)\right]
$$
and continue by the constant $a\sqrt h\,c$ above it. The gradient is continuous at the join and vanishes on both walls. These are $H^2$ streamfunctions. Only velocity and the primitive enter this test. The integrated gradient terms and Laplacian terms vanish above the strip.

Use $a=3.5$, $\delta/h\in\{1/4,1/128\}$, four layer widths from $1/2$ to $2^{-20}$ and five pairs $(c,d)$ as listed in the code. Integrate with 512 samples per horizontal period and 128 quadrature points on each side of the weight transition. The code checks both terms of (4) separately, equality of the squared Hessian and Laplacian norms, the Hardy bound and the signed sum of both terms against $I$. It also checks the constancy of $hI$ across the four dilations, which follows directly by changing coordinates. In the [output](wall_check.txt) the moving-weight contribution reaches over 73 percent of the integral, so omitting it would fail the test by a large margin. These are floating-point diagnostics.
