# A regular equilibrium with compactness above 0.494853008

We give the microscopic distribution and central potential explicitly. A rational enclosure of its field equations proves that the upper bound in [the main theorem](proof.md) is close to attainable.

## Admissible profile

Set $e_*=1/2$, $w_c=37/40$, $l_c=e_*\sqrt{1-w_c}$, $y_c=-\log l_c$, $\delta=10^{-40}$ and $\rho_0=3/(4\pi)$. Write $v_+=\max(v,0)$ and set
$$
 \psi_\delta(e)=\frac{35}{32\delta}
 \left(1-\left(\frac{e-e_*}{\delta}\right)^2\right)_+^3,
 \qquad
 L=\frac{\rho_0 l_c^4}{4\pi e_*^3\sqrt{w_c}},\qquad
 \varphi(\eta)=L[\psi_\delta(1-\eta)+\delta\eta_+].
$$
The bump has integral one. This profile is continuous, $C^2$ for positive arguments, positive there, zero for nonpositive arguments, and at least $L\delta\eta$ near zero. Thus $k=1$ in the task's cutoff condition. Proposition 3.1(b) with central value $y_c>0$ gives a regular, static, asymptotically flat solution with compact matter support and an energy cutoff $E_0\in(0,1)$ fixed by normalization at infinity. The static equation, isotropic pressure identity, and the strictly decreasing radial density inside matter give the field and mean-density conditions of Problem 86. The positive central density gives strictly positive enclosed mass at every positive radius. [Rein, Proposition 3.1 and the ensuing remark](https://arxiv.org/html/2305.02098v1#S3)

## Field equations in the verification interval

Put $z=r^2$, $A=m(r)/r^3$, $l=e^{-y}$ and $s=\sqrt{(1-l^2/e_*^2)/w_c}$ where this square root is positive. In this construction $w=w_c s^2$ is an energy coordinate. For the narrow, regular distribution it need not equal the actual ratio $3p/\rho$. Write $D_\delta=\rho/\rho_0$ and $W_\delta=3p/\rho_0$. Then
$$
 2z A'=3(D_\delta-A),\qquad
 2w_c s(1-2zA)s'=-(1-w)(A+W_\delta),\qquad
 s(0)=1,\quad A(0)=D_\delta(1).
$$
Primes here denote $d/dz$. The identities follow from $m'=4\pi r^2\rho$ in the radius variable and the static lapse equation. The compactness is $2zA$.

For a unit point mass of normalized energies at $e_*$ the comparison functions are
$$
 D(s)=\frac{(1-w_c)^2s}{(1-w)^2},\qquad W(s)=wD(s).
$$
Indeed the density kernel at $e_*$ is $e_*^3\sqrt{w_c}s$ and $(l_c/l)^4=((1-w_c)/(1-w))^2$. We only use these elementary functions to bound the two moments of the regular distribution.

Uniformly for $0.85\le s\le1.01$,
$$
 |D_\delta-D|,\ |W_\delta-W| < 512\delta.
$$
To see this, $0.1<l<0.3$ over this interval and $l_c<0.14$. The two integral kernels are $K_1(e)=e^2\sqrt{e^2-l^2}$ and $K_2(e)=(e^2-l^2)^{3/2}$. On the bump support, $0.49<e<0.51$ and $\sqrt{e^2-l^2}>1/3$. Hence $|K_1'|,|K_2'|<4$. The normalized bump averages either kernel within $4\delta$ of its value at $e_*$. The tail contributes at most $\delta$ because $0\le K_i\le1$ on $[l,1]$. Both integrals have normalized prefactor $(l_c/l)^4/(e_*^3\sqrt{w_c})<64$. Combining these estimates gives the stated conservative error. In particular $A(0)$ lies strictly between $1\pm72\cdot10^{-18}$.

## Enclosing both radial functions

The certificate [mono-tube.json](mono-tube.json) consists of 69 adjoining polynomial pairs, all with rational coefficients. On cell $i$ let $\xi=40z-i\in[0,1]$. The stored coefficients in increasing powers of $\xi$, divided by the common scale, give $a(z),s_0(z)$. Both are continuous across the cell boundaries and start at one. Define
$$
 A_\pm=a\pm72\cdot 10^{-18}(1+z)^{13},\qquad
 S_\pm=s_0\pm10^{-18}(1+z)^{17}.
$$
Throughout every closed cell the verifier checks $A_->0$, $S_->0.85$, $S_+<1.01$, $1-w_cS_+^2>0$ and $1-2zA_+>0$.

For each sign $\sigma\in\{-1,+1\}$ put $S=S_\sigma$, $b=1-w_c S^2$, $w=1-b$, and $d=(1-w_c)^2S$. Two further exact inequalities hold on the entire cell:
$$
 \begin{aligned}
 \sigma[(2zA_\sigma'+3A_\sigma)b^2-3d]&>10^{-26},\\
 \sigma[2w_c S(1-2zA_{-\sigma})bS'+b^2 A_{-\sigma}+wd]&>10^{-26}.
 \end{aligned}
$$
For the mass equation $D(s)$ is increasing, so on the upper mass face the worst comparison uses $S_+$ and on the lower face it uses $S_-$. The true mass residual changes by at most $3\cdot512\delta$, since $0<b<1$. For the second equation, at fixed $S$ the scalar derivative decreases with $A$, because $W_\delta\ge0$ and the derivative of $(A+W_\delta)/(1-2zA)$ with respect to $A$ is $(1+2zW_\delta)/(1-2zA)^2>0$. Its worst case is the opposite mass face $A_{-\sigma}$. Replacing $W$ by $W_\delta$ changes the displayed residual by at most $512\delta$. Both errors are smaller than $10^{-26}$.

The initial state is strictly inside both intervals. At a first positive-radius exit the corresponding strict sign contradicts the derivative from the left, including at a shared endpoint of two cells. The interval constraints keep $s$ real and the metric static. Thus the exact regular steady state stays inside the tube through $z=69/40$. The integer polynomial signs are checked by bounding monomials on $0\le\xi\le1$. In this certificate every inequality passes on the full cell. At the endpoint the verifier evaluates the two faces as rational numbers and obtains
$$
 0.494853008 < 2zA_- < 2m(r)/r < 2zA_+ < 0.494853009 .
$$
The radius in this expression is $r=\sqrt{69/40}$. The construction gives a lower bound for the class supremum, and makes no assertion that this radius maximizes compactness in the example.
