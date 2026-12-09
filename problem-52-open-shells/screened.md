# Four-electron comparison at the light charges

Let $E_j(Z)$ denote the exact spectral infimum in Hartree units. The calculation gives $D_3(Z)=E_2(Z)+E_4(Z)-2E_3(Z)>0$ for every integer $4\le Z\le13$. At charge four it gives $E_4(4)\ge-14.985$ and $D_3(4)>0.002428$ hartree. The input at charge two is a theorem of Shelley, Yang and Tartakovsky under their stated computational assumptions. Their Theorem 1.1 and Lemma 5.3 give $E_4(2)=E_2(2)>-2.903724674$. We use the weaker rational value $\ell=-2.903725$. Their preprint appeared after the November 6 benchmark cutoff. This extension uses that later input and is submitted for mathematical review outside the frozen run. [Helium and lithium, Sections 1, 4 and 5](https://hexagonmath.org/pdf/2611.00325v1)

## Comparison on the full space

Write $T=-\frac12\sum\Delta_i$, $V=\sum |x_i|^{-1}$ and $W=\sum_{i<j}|x_i-x_j|^{-1}$. For $a=Z-2$, $\tau>0$, $q=a+\tau$, dilate by $x=qr$ and divide the Hamiltonian by $q$. Then

$$H_4(Z)/q\simeq B+G,\quad B=aH_0+C,\quad H_0=T-V,\quad C=\ell/\tau,\quad G=\tau T-2V+W-C\ge0.$$

The positivity follows by a second dilation of $H_4(2)$. Put $K=W-(2-\tau)V$, so $G=\tau H_0+K-C$. In the sector $M_L=M_S=0$, work with each parity. All orbital representations have integer angular momentum, and four spin-half electrons have integer total spin. Any lower-energy spectral subspace therefore occurs also in these magnetic projections. This argument applies to the full Hamiltonian by its rotation symmetries.

Choose $P$ spanned by all parity-compatible Slater determinants with both $1s$ spin orbitals occupied and valence principal quantum numbers $(n,m)$ in the finite list in the certificate. The underlying hydrogenic orbitals are orthogonal. Write $Q=I-P$, $A=PGP$ on $P$ and $U=QKP$. If $B_Q-e>0$, the form inequality $G\ge GP A^{-1}P G$ gives, after eliminating $Q$ at the energy $e$,

$$B_P-e+\bigl(A^{-1}+A^{-1} R A^{-1}\bigr)^{-1},\qquad R=U^*(B_Q-e)^{-1}U.$$

For any positive diagonal $J\ge e-B_P$, it suffices to prove $A>0$ and $A J^{-1}A-A-R>0$. We use $J_{ii}=\max(e-B_i,3/10000)$ in the orthonormal basis. In the unnormalized determinant basis the middle diagonal of the first product is $1/(J_{ii}\|d_i\|^2)$. A successful test yields $E_4(Z)\ge qe$ for all states, including those with electrons in the continuous spectrum. [Exact matrix replay](verify_anchor.py)

## Resolvent bounds by occupations

Label $c,v$ the actual numbers of $1s$ and second-shell electrons. On the configurations with $c<2$ the baseline weight $f(c,v)$ used to bound $(B_Q-e)^{-1}$ is $1/(C-a s-e)$. For $c+v\le1$ take $s=2/3$. For $c+v\ge2$, put $h=4-c-v$. Take $s=c/2+v/8+h/18$ for $h\ne1$. For $h=1$ take $s=c/2+v/8+1/(2(t+1)^2)$ and restore the exact weight separately on the virtual shells $3,\dots,t$. Set $f(2,v)=0$. Expand $f$ on the integer counts in $\binom ci\binom vj$ by finite differences. The order-one coefficients vanish. Matrix elements of the remaining counting products are sums of norms of annihilations in two, three or four specified orbitals. The constant term multiplies $PK^2P$. These rules hold for off-diagonal matrix entries by polarization.

On the configurations with both core electrons use $w_0=1/[C-a(1+1/(r+1)^2)-e]$ when neither valence electron lies in a shell up to $r$. For one valence orbital in shell $n\le r$ and the other above $t$ use $w_n=1/[C-a(1+1/(2n^2)+1/(2(t+1)^2))-e]$. Start from the weight $w_0+\sum_{n=2}^r(w_n-w_0)N_n$ on the full-core projection. On every configuration $2\le n\le r$, $n\le m\le t$, change it to the exact inverse level, or to zero on $P$. All remaining orbitals have the stated lower one-body energies, including the continuum, so the resulting weight majorizes the required inverse. All possible complementary denominators are explicitly tested for positivity.

The squared moments of $K$ follow by expansion into $W^2$, $WV$ and $V^2$. The signed determinant permutations enforce Pauli antisymmetry. Products against one or two fixed spectators reduce to the Newton multipoles and squared Coulomb integral in [the second-shell calculation](second-shell.md). Their powers and radial normalizations are generalized to arbitrary hydrogen levels. [Coulomb integrals](coulomb.py) · [Contractions](spectators.py) · [Full-core contractions](core_channels.py)

## How the continuum is retained

For a fixed set of three spectators and one coordinate outside the enumerated shells, put $D=h_0-\gamma\ge0$ on its one-electron complement with $\gamma=-1/[2(t+1)^2]$. The actual denominator is $d+aD$ there with $d>0$. For a source $f$ and any finite radial trial $y$ in the domain of $D$, the spectral theorem and completion of a square give

$$\langle f,(d+aD)^{-1}f\rangle\le
 \|f\|^2/d-(a/d)\{2\operatorname{Re}\langle Dy,f\rangle
                 -a\|Dy\|^2-d\langle y,Dy\rangle\}.$$

Indeed the supremum of the brace is $\langle f,D(d+aD)^{-1}f\rangle$. Choosing finitely many trial functions leaves the original $\|f\|^2/d$ estimate on all untested directions. The functions are $r^{l+j}e^{-br}$ with their low hydrogenic projections removed. The full calculation uses finitely many angular components. Omitting a trial in a channel only gives a weaker bound. Spectator subspaces are disjoint because the remaining orbital is outside all the specified shells. [One-coordinate radial integrals](continuum.py)

At $Z=4$ the same inequality is also used when precisely two orbitals lie outside the baseline cutoff. With two remaining coordinates set $D=(h_1-\gamma)+(h_2-\gamma)$ and $\gamma=-1/[2(p+1)^2]$. Here $p=r$ for the two occupied core spin orbitals and $p=2$ for the other internal spectator pairs. Only those two-particle subspaces where the scalar baseline weight actually applies are used. For each angular and spin pair choose product radial trials with each coordinate orthogonal to all hydrogenic shells through both $p$ and the largest shell used in $P$. The code constructs this orthogonality exactly by a finite polynomial nullspace. Therefore $\langle D y,f\rangle$ contains only genuine double replacements from $W$ with the given spectator pair. This gives signed two-body Coulomb integrals. The spectator determinant norms and the $1/2$ from the two remaining ordered particle coordinates are included. Angular products span orthogonal subspaces of the ordered tensor product, so their quadratic lower certificates may be added. No antisymmetry is required of the test vector in that tensor product. The physical source is itself antisymmetric. [Two-coordinate radial integrals](double_virtual.py)

In either construction the Gram matrix is $G_{ij}=a\langle D u_i,D u_j\rangle+d\langle u_i,D u_j\rangle$, and $F_{ij}=\langle D u_i,f_j\rangle$. Numerical linear algebra proposes a coefficient matrix $Y$. The replay converts it to rationals and uses the exact lower form $F^*Y+Y^*F-Y^*G Y$. Its validity holds for every $Y$, including linearly dependent trials. Logarithms are enclosed by a convergent rational series. The final positive-definiteness tests subtract a spectral-norm allowance for every rounded entry and then use exact positive pivots.

## Bounds in the neighbouring sectors

At every charge the two-electron lower bound uses the Hylleraas trial and the excited-level comparison in [the low-charge proof](low-charge.md). The three-electron variational upper bound uses either the single determinant from that proof or the Gaussian trial recorded in [the certificate](anchor.json). In the latter case fix the spin component with two up electrons and one down, and antisymmetrize under exchange of the two up labels. Full spin-space antisymmetrization over all labelings gives the same quotient, since distinct spin components are orthogonal. The spatial Gaussians in charge-one units are $\exp(-\sum_{ij} A_{ij}x_i\cdot x_j/2)$, with positive diagonal nuclear and nonnegative pair exponents. For a pair of Gaussians set $S=A+B$, $M=S^{-1}$. Up to a common constant the overlap is $(\det S)^{-3/2}$, the one-body kinetic ratio is $(3/2)\operatorname{tr}(AMB)$, and the Coulomb ratio for direction $d=e_i$ or $e_i-e_j$ is $\sqrt{2/\pi}/\sqrt{d^*Md}$. These follow from integration of a three-dimensional Gaussian marginal. The replay encloses every term with integer square roots and rational bounds on $\pi$, subtracts the exchange terms, and verifies normalization and the sign before division. [Gaussian energy integrals](gaussians.py)

At $Z=1$ the Lieb ionization bound and HVZ give $E_4=E_3=E_2$. At $Z=2$ that identity is the cited recent helium result. In both cases $D_3=0$. This work leaves $Z=3$ open in the three-electron comparison. [Lieb's bound](https://doi.org/10.1103/PhysRevA.29.3018)

## A second reference ion

For integer charges from 6 through 13 the calculation also admits a hydrogen reference based on Hill's spectral theorem and Lieb's ionization bound. For general reference charge $\alpha$ with $E_4(\alpha)\ge\ell$, take $a=Z-\alpha$, $q=a+\tau$, $C=\ell/\tau$ and $K=W-(\alpha-\tau)V$. The same comparison then holds because $\tau T-\alpha V+W\ge C$. The complementary energies, finite matrices and positive pivots are reconstructed for these parameters. The trials for $E_2(Z)$ and $E_3(Z)$ are held fixed. [Independent replay using the hydride reference](verify_anchor.py)

For $\alpha=1$ the nonbinding of the third and fourth electrons gives $E_4(1)=E_2(1)$. Hill proves that the two-electron negative hydrogen ion has exactly one bound level below its threshold $\beta=-1/2$. Choose $L=-0.53$, $m=(L+\beta)/2$, $b=9/10$. In the coordinates scaled by $b$, let $p$ be the supplied polynomial of total degree five with even powers of $t$ and consider $e^{-s}p$ with singlet spin. With $D=u(s^2-t^2)$ and $A p$ the numerator of $(H_0+1)$ from the [two-electron proof](low-charge.md), the residual numerator for the physical $H_2(1)-m$ is

$$b^2 A p-(b^2+m)Dp+(b^2-b)4su\,p+b(s^2-t^2)p.$$

The replay bounds its squared norm divided by the trial norm strictly below $(\beta-L)^2/4$. By the spectral theorem the open interval $(L,\beta)$ therefore contains spectrum. Hill's uniqueness theorem implies that this is the ground energy. This supplies $\ell=-0.53$ by exact integration, independently of the recent helium result. The charge-one route for $Z\ge6$ uses no numerical energy from that result. [Hill, 1977](https://doi.org/10.1103/PhysRevLett.38.643) · [Lieb, 1984](https://doi.org/10.1103/PhysRevA.29.3018) · [Hydride integral check](hydride.py)
