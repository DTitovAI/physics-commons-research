# Sharp short-time focusing in the nonlinear equation

This supplement to [Theorem 1](proof.md) concerns the smallness test and its estimates. It gives **no** example of a finite-time singularity.

Fix a smooth bump $0\le\psi\le1$ equal to one on $[-1,1]$ and zero outside $[-2,2]$. For $0<r<1/8$ and sufficiently small fixed $a>0$ choose
$$
 g_r(y,\phi)=\frac{a}{r^2}\psi(\phi/r)
 \psi\left(\frac{(y+r^2 e_\phi)\cdot e_\phi}{r^4}\right)
 \psi\left(\frac{(y+r^2 e_\phi)\cdot e_\phi^\perp}{r^3}\right)
$$
with the angular bump extended periodically. This is a compactly supported smooth density. It launches a narrow set of headings towards the origin. It has mass comparable to $a r^6$. At scale $s\le r$, integrate the packet weight of the main proof in space for each angle at a cost $C s^7$. The angular interval has length at most $4r$. At $s\ge r$ use the mass bound. This gives
$$
 K_s(g_r)\le C a\min\{s/r,(r/s)^6\},\qquad K_r(g_r)\ge c a,
$$
where the last inequality follows by taking the target $x=0$ on the plateau. In particular every member gives a global solution by the same choice of $a$.

At time $r^2$ and point zero, consider any terminal angle $|\theta|\le r/8$. Run the reverse path of Section 2 with the **actual** nonlinear field, now known on the entire interval. The integral of the angular drift magnitude along any such path is bounded by
$$
 \int_0^{r^2}\|J(s)\|_\infty ds\le C a r .
$$
The same upper bound applies to the absolute integrated potential. Take $a$ small enough that $Car\le r/8$. The event $\sup_{0\le u\le r^2}|\sqrt2 W_u|\le r/8$ has fixed positive probability by Brownian scaling. On it, the reverse angles all lie within $3r/8$ of zero, and all are within $3r/4$ of the final reverse angle $\phi$. With $y$ the reverse terminal position, $y=-\int_0^{r^2}e_{\theta(u)}du$. Thus the longitudinal displacement relative to $-r^2 e_\phi$ is at most $(3r/4)^2 r^2/2$ and the transverse displacement at most $3r^3/4$. The reverse path lands on the plateau. The potential contributes at least $\exp(-Car)$. The positive Feynman–Kac representation therefore gives
$$
 f_r(r^2,0,\theta)\ge c a/r^2 \quad (|\theta|\le r/8),
 \qquad \rho_r(r^2,0)\ge c' a/r .
$$
Both time powers in (2) are consequently optimal over the indicated small class. More precisely, replacing the test size by $\sup_{s\le1}s^\beta K_s$ for **any** $\beta>0$ gives size at most $C a r^{\min(\beta,6)}$. No uniform estimate of the same form, linear in that weaker size, can hold even for these globally evolving smooth data.

### Bounded-density variant

Omit the angular bump and change the amplitude to $a/r$. At a fixed point $y$ the set where the two spatial cutoffs are nonzero has angular length $O(r)$, since $|y+r^2 e_\phi|\le C r^3$. Thus $\|\rho_0\|_\infty\le C a$ independently of $r$. Section 5 of the main proof gives global existence. For every terminal angle use the same Brownian event around that angle. The argument needs only the angular differences and gives $\rho_r(r^2,0)\ge c a/r$. Even for small uniformly bounded initial spatial density the short-time amplification can be arbitrarily large. Each individual solution remains bounded on finite time intervals.
