# When does a finite potential jump have a Scott-order cost?

## Claim

For the total-energy part of [PC-6505](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6505), consider spin-$1/2$ electrons, kinetic operator $-\Delta/2$, pair repulsion $1/|x-y|$ and the external potential of the card. Write $E_\zeta$ for the electronic ground-energy infimum at $\zeta N$ electrons, $N>0$ fixed, along all allowed integer particle counts. With
\[
 D(f)=\tfrac12\iint f(x)f(y)|x-y|^{-1}\,dx\,dy,\qquad
 c=\tfrac3{10}(3\pi^2)^{2/3},
\]
let $\rho$ minimize $c\int\rho^{5/3}+\int v\rho+D(\rho)$ at mass $N$, with value $E_{\rm TF}$. Put $U=\rho*|\,\cdot\,|^{-1}$ and $W=v+U-\mu$ with the Thomas–Fermi multiplier $\mu$. Thus $\rho=n(W)$ for $n$ in [the interface lemma](interface.md).

**Class of potentials.** Assume a finite-energy Thomas–Fermi minimizer as above and strict exterior binding, $W\ge\eta>0$ outside a compact set. Allow a finite disjoint union $\Sigma$ of compact two-sided Lipschitz interfaces and finitely many distinct points $x_j$ away from them. On bounded regions $v$ is $C^3$ off these sets and has continuous one-sided extensions near the interfaces. At a centre
\[
 v(x)=-Z_j/|x-x_j|+o(|x-x_j|^{-1}),\qquad Z_j\ge0.
\]
In ordinary balls at distance comparable to small $r$ from a centre, assume $|\partial^\alpha v|\le C r^{-1-|\alpha|}$ for $0\le|\alpha|\le3$. Near an interface at distance comparable to $r$, use $C r^{-|\alpha|}$. These conditions allow confining traps, finite steps, and weaker isolated singularities. They do not require the traces to lie on opposite sides of the Fermi level. At infinity take $v$ locally regular and bounded below there. This formulation excludes a neutral Coulomb tail with zero binding margin at infinity.

**Theorem.** If $W_1,W_2$ are the traces on $\Sigma$, then
\[
 E_\zeta=\zeta^{7/3}E_{\rm TF}
 +\zeta^2\left(\frac12\sum_j Z_j^2+
          \int_\Sigma S(-W_1,-W_2)\,dA\right)+o(\zeta^2),            \tag{1}
\]
where, with $d\nu(t)=dt/(\pi\sqrt{t(1-t)})$ on $(0,1)$,
\[
 S(a,b)=\frac{[a]_+^2+[b]_+^2-2\int[ta+(1-t)b]_+^2\,d\nu(t)}{8\pi}.
\]
In this class a nonzero term at order $\zeta^2$ occurs **if and only if** there is a positive Coulomb coefficient or a genuine jump on a set of positive area with at least one trace of positive Thomas–Fermi density. There is no cancellation. On a portion occupied on both sides the cost is exactly $(v_1-v_2)^2/(32\pi)$ per unit area, independent of the screening field. Thus no singular nucleus or infinite wall is necessary at this order. The result leaves lower powers, logarithms, exact Kohn–Sham exchange and general potentials open.

## Reduction to the screened one-particle calculation

First, $U$ is bounded by splitting the Coulomb integral at radius one and using $L^1\cap L^{5/3}$. Hence $W$ has the same point coefficients as $v$. It also has the stated derivative bounds in ordinary balls. For detail, on concentric balls rescale $x=x_0+ry$, set $f^2=r^{-1}$ near a centre and $f^2=1$ otherwise. The potential $U/f^2$ is bounded and its negative Laplacian in $y$ is
$4\pi r^2 f n(W/f^2)$, uniformly bounded. Interior Poisson estimates first give uniform $C^{1,\alpha}$ bounds for $U/f^2$ for any fixed $0<\alpha<1/2$ on a smaller ball (use interior $W^{2,p}$ with $p$ large). Since $n$ is locally $C^{1,1/2}$, interior Schauder estimates on a further smaller ball give the needed third derivatives. One-sided continuity of $W$ follows from continuity of $U$, also obtained directly by translating the truncated kernel. The bounds suffice regardless of the geometry of the turning set inside a smooth piece.

Scale positions by $x=\zeta^{1/3}r_{\rm phys}$ and put $h=\zeta^{-1/3}$. In units of $\zeta^{7/3}$, the Hamiltonian is
\[
     h^3\sum_i(T_h+v)_i+h^6\sum_{i<j}|x_i-x_j|^{-1},
     \qquad T_h=-h^2\Delta/2 .
\]
Write $\Gamma$ for the spin-inclusive one-body density matrix and $\sigma=h^3\rho_\Gamma$. Its trace is $Nh^{-3}$ before multiplying by $h^3$. By Lieb–Thirring and Lieb–Oxford, the scaled kinetic energy controls $\int\sigma^{5/3}$ and the interaction is at least $D(\sigma)-Ch^2\int\sigma^{4/3}$. These inequalities and the Coulomb norm bound used below are recalled in [Solovej–Spitzer, Theorems 2–4](https://arxiv.org/abs/math-ph/0208044). On bounded-energy minimizing sequences $\int\sigma^{5/3}$ is uniformly bounded. Indeed the negative part of $v$ on compact sets belongs to $L^{5/2}$, the exterior negative part is bounded, the true interaction is nonnegative, and a bounded upper trial follows for instance from filling a fixed cube away from the singularities by Dirichlet orbitals. Their scaled kinetic energy and scaled densities are bounded. Interpolation at fixed mass bounds $\int\sigma^{4/3}$.

The direct energy has the exact rearrangement
\[
 h^3\operatorname{Tr}((T_h+v)\Gamma)+D(\sigma)
 =h^3\operatorname{Tr}((T_h+W)\Gamma)+\mu N-D(\rho)+D(\sigma-\rho).
                                                               \tag{2}
\]
Also $E_{\rm TF}=\int p(W)+\mu N-D(\rho)$ by pointwise Legendre minimization. Dropping the nonnegative last term and using the trace lower bound in [the localization proof, (1)](localization.md) proves the lower half of (1), since $h^2=o(h)$.

## Keeping the exact integer particle number

Fix large $R$ in the localization proof. Take its trials $\gamma_s$ for $W-s$ at $s=\pm h^{2/3}$. If $M_s=\int n(W-s)$, then
\[
 M_s=N+s\int(-n'(W))+o(|s|).
\]
The integral is finite and strictly positive by binding and positive mass. Dominated convergence applies since $|W|^{1/2}$ is locally integrable and all occupied regions stay bounded. The normalized trial masses differ from $M_s$ by $O_R(h^{5/6})$, so they straddle $N$. Take a convex combination $\Gamma$ with trace exactly $Nh^{-3}$.

For either trial, restoring $W$ costs $s h^3\operatorname{Tr}\gamma_s$. In the sum with the bulk energy $\int p(W-s)$ the linear terms cancel, with error $O_R(s^2+|s|h^{5/6})=o(h)$. The continuous surface coefficient changes by $o(1)$ and the core coefficients are unchanged. Moreover
\[
 \|h^3\rho_\Gamma-\rho\|_{6/5}\le C_R(h^{5/6}+h^{2/3}).
\]
Indeed the derivative of $n$ over these shifts has an $L^{6/5}$ majorant on the common compact region. Thus $D(\sigma-\rho)=o_R(h)$ by Hardy–Littlewood–Sobolev, precisely the error required in (2).

Here is the fixed-number variational step. For a finite-rank contraction at integer trace, use its natural spin orbitals. Choose two fractional occupations and move their values in opposite directions to one of the two ends of the allowed segment. Randomize the endpoint so that each occupation is preserved in expectation. Pairwise products do not increase in expectation by concavity for the chosen pair and affinity for all others. Iterate to get an integer-rank Slater determinant at fixed particle number in each sample. The expected one-body energy is unchanged and the expected interaction is bounded above by the direct energy. Indeed each distinct orbital pair has nonnegative direct-minus-exchange integral by antisymmetry, and exchange is nonnegative by positivity of the Coulomb kernel on the transition density. Diagonal direct terms can only enlarge the upper bound.

For trace-class trials of finite kinetic energy, truncate their natural orbitals for each fixed $h$ and restore the missing tail mass in one retained orbital with spare capacity, which exists for infinite rank at fixed trace. The added occupation tends to zero. The tail kinetic energy tends to zero and the potential integrals converge by form bounds on the bounded support. Tail densities vanish in $L^1$ and $L^{6/5}$ by the kinetic inequality and interpolation. This justifies the same upper bound without a rank restriction. Apply (2), then let $h\downarrow0$ at fixed $R$ and finally $R\to\infty$. This proves (1).

## An explicit example without a nucleus

One can prescribe the screened profile first, avoiding any assumption that a bare step is occupied. Take $W=-2$ inside the unit sphere and $W=|x|^2-2$ outside, put $\rho=n(W)$, $N=\int\rho>0$ and **fix** $v=W-U$ with $U=\rho*|\,\cdot\,|^{-1}$. This is a confining potential. Its Thomas–Fermi equation at $\mu=0$ and convexity give the required minimizer. Its one-sided regularity follows by the same local estimates used above, with prescribed $W$. The screened traces give $a=2,b=1$. Hence the coefficient of $\zeta^2$ in the full energy is $4\pi/(32\pi)=1/8$ with no point contribution.

A bounded variant takes the same interior and $W=1-2\exp(1-|x|)$ outside, with $v=W-1-U$, $\mu=-1$ and $N$ again set by the prescribed profile. It has the same coefficient, strictly positive exterior margin and a Coulomb tail of strength $N$ in the unscaled potential. Formula (1) concerns energy infima and does not need a separate finite-particle binding theorem.
