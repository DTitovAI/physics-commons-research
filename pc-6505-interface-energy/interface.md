# The finite step and its energy per unit area

This note uses the signed negative part $[s]_-=\min(s,0)$, the positive part $[s]_+=\max(s,0)$ and two spins. Use kinetic energy $-h^2\Delta/2$. The potential is measured relative to the Fermi level.

Set $W=-a$ to the left of a plane and $W=-b$ to its right. Let $p(w)$ be the signed phase-space energy density
\[
 p(w)=\frac{2}{(2\pi)^3}\int_{\mathbb R^3}[|q|^2/2+w]_-\,dq,\qquad
 n(w)=p'(w)=\frac{[-2w]_+^{3/2}}{3\pi^2}.
\]
For the whole-space Hamiltonian $H$ with this step let $k(u)$ be the difference between the spin-summed diagonal of $[H]_-$ at $h=1$ and the appropriate bulk value $p(W)$ at signed normal coordinate $u$. For bounded $a,b$, uniformly even at turning values,
\[
 |k(u)|\le C(1+|u|)^{-2},\qquad
 \int_{\mathbb R} k(u)\,du =
 S(a,b)=\frac{[a]_+^2+[b]_+^2-2\int_0^1[sa+(1-s)b]_+^2\,d\nu(s)}{8\pi},
 \qquad d\nu(s)=\frac{ds}{\pi\sqrt{s(1-s)}}.                   \tag{I}
\]

## Resolvent calculation

Fourier integration over the two tangential directions reduces the diagonal to that of $g(L)$ for the one-dimensional normal operator $L=-\partial_u^2/2+W$. Indeed the transverse integral including spin gives
\[
 g(y)=\frac{2}{(2\pi)^2}\int_{\mathbb R^2}[y+|q|^2/2]_-\,dq
     =-\frac{[-y]_+^2}{2\pi}.
\]
Cut $g$ off smoothly below a common lower spectral bound, leaving it unchanged on the spectra in question.

Write $w_1=-a,w_2=-b$, $\kappa_j=\sqrt{2(w_j-z)}$ with positive real part for nonreal $z$. On side $j$ at distance $r$ from the plane the excess diagonal of $(L-z)^{-1}$ over the constant operator on the full line is
\[
 R_j(r,z)=\frac{\kappa_j-\kappa_{3-j}}{\kappa_j+\kappa_{3-j}}
                 \frac{e^{-2\kappa_j r}}{\kappa_j}.
\]
This follows by matching value and derivative at zero. The free Green function is $e^{-\kappa_j|u-v|}/\kappa_j$ by the derivative jump $-2$. Both roots lie in the same quadrant, so the reflection factor has modulus at most one. Integration gives
\[
 \int_0^\infty (R_1+R_2)\,dr
 =-\frac{(\kappa_1-\kappa_2)^2}{2\kappa_1^2\kappa_2^2}
 =\frac1{2\sqrt{w_1-z}\sqrt{w_2-z}}
       -\frac14\left(\frac1{w_1-z}+\frac1{w_2-z}\right).
\]
The reciprocal product of the square roots is the $\nu$-average of $1/(s w_1+(1-s)w_2-z)$. Substitute $s=\sin^2\theta$ below the spectrum and continue analytically. Applying the signed measure on the right to $g$ gives (I).

Here is justification at the nonsmooth Fermi edge. Extend the cut-off $g$ to $G(x+iy)=\chi(y)(g(x)+iyg'(x))$, where $\chi=1$ near zero with compact support. Then $|\partial_{\bar z}G|\le C|y|$ almost everywhere since $g'$ is Lipschitz. The scalar Cauchy–Green formula represents $g(\lambda)$ by the area integral of $\partial_{\bar z}G/(\pi(\lambda-z))$ (equivalently smooth $g$ first with uniform second-derivative bounds). Apply spectral calculus. On the integration box $\Re\kappa_j\ge c|y|$ and $|\kappa_j|^{-1}\le C|x-w_j|^{-1/2}$, integrable in $x$ uniformly. Hence the absolute bound for the excess is $C\int_0^C y e^{-cyr}\,dy\le C'(1+r)^{-2}$. This also justifies taking the localized diagonal, for example first testing the Green kernel on approximate point masses on either open side. The same bound controls the reflected term off diagonal on the same side. Integration in $r$ and functional calculus may therefore be interchanged. The value at the plane itself has zero measure.

## Sign and localization

The secant inequality for $s\mapsto[sa+(1-s)b]_+^2$ and symmetry of $\nu$ give $S\ge0$. Equality holds precisely if $a=b$ or $\max(a,b)\le0$. More quantitatively,
\[
 \frac{([a]_+-[b]_+)^2}{32\pi}\le S(a,b)\le\frac{(a-b)^2}{32\pi}.
\]
Indeed the lower estimate replaces the positive part of the mixture by the mixture of the positive parts. The upper one uses convexity of the squared negative part and the same secant formula for the full square. Both use $\int s^2d\nu=3/8$ and $\int s(1-s)d\nu=1/8$. If both are nonnegative, $S=(a-b)^2/(32\pi)$. At fixed $a>0$ and $b\to-\infty$ one obtains $a^2/(8\pi)$ by dominated convergence.

For a real cutoff $\phi$ of size at most one supported in a ball of radius $C\ell$, with derivative bounded by $C/\ell$ and $\ell\ge h$, the normalized traced diagonal equals
\[
 h^3\operatorname{Tr}\phi[H]_- \phi
 =\int\phi^2p(W)+h S(a,b)\int_{\rm plane}\phi^2\,dA
  +O\!\left(h\ell^2\,\frac{1+\log(\ell/h)}{\ell/h}\right).            \tag{II}
\]
In normal coordinates the excess is $k(u/h)$ after normalization. Replace the squared cutoff by its value on the plane. Bound the change by $C\min(1,|u|/\ell)$ on projected area $O(\ell^2)$ and integrate (I).

For any density matrix $0\le\gamma\le1$, the localized grand energy of $\phi\gamma\phi$ is bounded below by the left side of (II) because $\phi\gamma\phi\le\phi^2$ and the positive part of $H$ contributes nonnegatively. The trial $\gamma=1_{H<0}$ gives this value plus
$h^5\int|\nabla\phi|^2\rho_\gamma/2$, by the double commutator with the kinetic energy. This costs $O(h^2\ell)$ since $h^3\rho_\gamma$ is bounded. Indeed $1_{H<0}\le e^{-H}$ and the Gaussian heat-kernel bound with factor $e^{\|W_-\|_\infty}$ follows by the product formula. All spin traces are already included.
