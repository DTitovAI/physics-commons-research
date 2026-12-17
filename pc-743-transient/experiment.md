# PC-743 • A transient sustained by spanwise stress

This calculation answers the request in [#2468](https://github.com/OpenRSI-Foundation/physics-commons/issues/2468) using specified initial data for the sPTT equations. Equation numbers refer to [the budget](proof.md). The analytic observation is a sign ambiguity for the instantaneous return in states satisfying the momentum and initial boundary equations. The evidence for a **finite time interval** is numerical. The state is a prepared perturbation with a large spanwise normal stress. It is neither a sample from a statistically steady turbulent run nor a measured travelling wave.

## Initial data and consistency

Use the box and material parameters of [Morozov, Lellep, Capocci and Linkmann, §III](https://arxiv.org/abs/2509.03175), at the high end of their Wi range. In (1) take
$$
 L_x=L_z=10,\quad R=0.01,\quad\beta=0.8,\quad
 \mathrm{Wi}=150,\quad\epsilon=10^{-3},\quad\kappa=5\,10^{-5},
 \quad\alpha=(1-\beta)/\mathrm{Wi}.
$$
All extensive integrals below are divided by horizontal area 100, with $y\in[-1,1]$ integrated without a further factor. Write
$$
 k=6\pi/10,\quad m=2\pi/10,\quad X=kx,\quad Z=mz,\quad
 f=(1-y^2)^6,\quad g=(1-y^2)^3,\quad d=25,\quad a=\pm0.02 .
$$
Here $m$ is the spanwise frequency denoted by $k$ in (7)–(10). Use
$$
 U=(1-y^2)/\beta,\quad
 v=U e_x+q,\quad
 q=(af\sin X\cos Z,0,-ak f\cos X\sin Z/m).
$$
Both signs use the same base flow. The perturbation has zero spanwise mean, is solenoidal and obeys no slip. Define
$$
 A=\beta a((k^2+m^2)f-f'')/\alpha,\quad
 A_*=\beta |a|(k^2+m^2+28)/\alpha,\quad e=Ra^2/(4\alpha),\quad
 \phi=df\cos X\cos Z.
$$
In this section only $A_*$ bounds $|A|/g$. Put $D_i=1+d_i g$ with
$$
 d_x=d+A_*/m+e+1,\quad d_y=d+1,\quad
 d_z=d+(1/m+2k/m^2)A_*+ek^2/m^2+1.
$$
The entries of the symmetric initial conformation are
$$
 \begin{aligned}
 C_{xx}&=D_x+\phi-ef^2\cos(2X),\qquad C_{yy}=D_y+\phi,\\
 C_{xz}&=(A/m)\sin X\sin Z,\qquad C_{xy}=C_{yz}=0,\\
 C_{zz}&=D_z+\phi+(2kA/m^2)\cos X\cos Z
                    -e(k/m)^2 f^2\cos(2Z).
 \end{aligned}
$$
In fact $|f''|=12|11y^2-1|(1-y^2)^4\le28g$. Each diagonal minus the absolute row sum of the off-diagonals is at least one. Hence $C$ is positive definite. All variable parts and their second derivatives vanish at the walls, so $\kappa\Delta C=0$ there initially. The constitutive equation determines $C_t$ including at both walls with their prescribed zero-diffusivity evolution.

At time zero set $p=\alpha C_{yy}$ and $\partial_t v=-U\partial_x q$. This derivative is solenoidal and zero on the walls. In momentum, $\beta U''+2=0$. The common $\phi$ is a pressure contribution. The mixed stress and extra spanwise normal stress contribute $\alpha A(\sin X\cos Z,0,-(k/m)\cos X\sin Z)$, cancelling $\beta\Delta q$. The two terms proportional to $e$ supply precisely
$$
 R(q\cdot\nabla)q=Ra^2 f^2\big(k\sin(2X)/2,0,k^2\sin(2Z)/(2m)\big).
$$
This verifies momentum including the nonlinear acceleration. In the evolution below neither the pressure nor a velocity derivative is prescribed from this formula after initialization.

## What the plane misses at time zero

Choose the fixed midplane weight $\chi=(1-y^2)^4$ and $i=x$. This extends the interior-window derivation by integration by parts, since $\chi=\partial_y\chi=0$ at both walls. Use the continuous unweighted $z$ average for the reference at the two endpoints. This window measures the midplane band over the horizontal periods, without tracking a single localized object. In (2),
$$
 T_{xx}=\chi\phi,\qquad (QC)_{hh}=\phi I_2,\qquad
 W=\frac{a k d}{4}\int_{-1}^1\chi f^2\,dy
 =\frac{a k d}{4}\,\mathrm{B}(1/2,17).
$$
The planar velocity from this in-plane stress vanishes because its force is a gradient. In (7) $h_B=0$, $p_B=-\phi$. The two states have identical in-plane conformation and identical $T$. Their values of $W$ have opposite signs and magnitude 0.1020362510. The acceleration in (5) has no matching spanwise frequency. This establishes the instantaneous ambiguity exactly. Even the initial storage is the same. It does not establish that both states occur along turbulent trajectories.

For a separate check of the initial return, write $H_T=(u\sin X\cos Z,v_1\cos X\cos Z,w\cos X\sin Z)$ and $h=\chi df$. With $s=k^2+m^2$, $D=-\partial_y^2+s$ the pressure-eliminated equations are
$$
 D^2 v_1=k^2 h',\qquad D l=mk h,\quad
 u=(-k v_1'+m l)/s,\quad w=(-m v_1'-k l)/s .
$$
Use $v_1=v_1'=l=0$ at the walls. The pressure amplitude is $(v_1'''-s v_1'-k^2 h)/s$. Setting $m=0$ gives the planar test ($\cos Z$ is then a passive label when computing the norms). [state.py](state.py) solves these equations by integrated Legendre polynomials. It checks (3) using $J'=\frac12\int\chi(1-b/c)c_t$ directly from the constitutive equation, and (5) by summing the separate stress projections. It also checks the reference stretch against the geometric mean $(E+\sqrt{E^2-F^2})/2$ for $c=E+F\cos Z$.

For positive $a$, the initial $J'=0.08766138$. Shear vanishes to roundoff, as also follows by averaging $(1-b/c)\sin^2 Z$ in $z$. The work split after division by $\beta$ is self $-0.010688$, remaining $xx$ $-0.001052$, $yy$ $+0.007470$, mixed $-0.018464$, $zz$ $+0.124770$. Equation (10) gives initial allowances $0.013471$, $0.582315$, $0.883767$, $0$ for in-plane, mixed, spanwise normal and inertial terms. See [initial checks](state.txt).

## Short evolution, without extra forcing

[evolve.py](evolve.py) evolves (1) over $0\le t\le0.16$. It uses complex Fourier coefficients of $X,Z$ at indices $-M,\dots,M$, and $3M+2$ points per horizontal phase for nonlinear products. These modes respect an invariant shorter streamwise period. In $y$ it uses Legendre–Gauss–Lobatto collocation with $N$ nodes for conformation. The Laplacian term in its equation is omitted at the two endpoints, where the constitutive ODE is integrated. No periodic mean conformation or stress is held fixed.

Velocity is Galerkin projected on no-slip solenoidal functions. For a nonzero horizontal wavevector $(l,r)$ one family uses a clamped polynomial $V$ as normal component with tangential components $i(l,r)V'/(l^2+r^2)$. The other has only tangential components along $(r,-l)$, vanishing at both walls. Each family has $B$ functions. The horizontal mean uses two independent tangential directions. Quadrature orthonormalization and diagonalization of the positive Stokes form give the viscous multipliers. Time stepping uses an explicit midpoint for the constitutive, advective and stress terms, with implicit viscosity at the predictor and trapezoidal viscosity in the final update.

At the sampled times the program constructs $H_T$ by the full solenoidal inverse and $h_A,h_B$ by separate planar solves. It recovers the planar pressure from the streamwise equation at nonzero streamwise frequency and from the zero-mean primitive of the normal force otherwise. It measures the actual acceleration using the instantaneous Galerkin right side plus convection. Equation (10) sums over nonzero spanwise harmonics after taking the planar norms. Integrals in time use composite Simpson quadrature at every fourth step.

### Positive branch

The next two tables use **interval means**, so a rate represents its time integral divided by 0.16. Multiply by 0.16 to get the integrated terms in (4),(5),(10). The finest run gives $J(0)=0.02930321$, $J(0.16)=0.04421224$.

| Budget (4) | Value |
| --- | ---: |
| Direct mean $W$ | 0.10683586 |
| Endpoint change per time | 0.09318145 |
| $D_\kappa$ | 0.00002053 |
| $D_\lambda$ | 0.01587464 |
| $B_{\rm mean}$ | −0.00000117 |
| $B_{\rm shear}$ | 0.00230508 |
| $B_{\rm move}$ | −0.00006445 |
| Reconstructed minus direct $W$ | 0.00000129 |

| Source (5), divided by $\beta$ | Signed contribution |
| --- | ---: |
| Stress template itself | −0.01335197 |
| Other in-plane components | 0.00695391 |
| Mixed components | −0.02095827 |
| Spanwise normal component | 0.13404026 |
| Acceleration | 0.00015194 |

Thus in this transient the $zz$ contribution alone is about 125% of the positive work. The other contributions sum to a loss. The planar stack gives $-0.00113312$. Its discrepancy from the full work is $0.10796898$. The four allowances in (10) are $0.01634135$ (in-plane), $0.64925046$ (mixed), $0.96754871$ ($zz$) and $0.00055443$ (acceleration). The first and last combined fall far short of the discrepancy. The total upper bound is loose. Attribution to $zz$ comes from the signed projection in (5), since large error allowances alone give no sign.

### Checks and scope

| $M,N,B$, steps | Mean $W$ | Mean $W_2$ | Endpoint budget residual |
| --- | ---: | ---: | ---: |
| 3,24,14,128 | 0.10683662 | −0.00113337 | $1.56\,10^{-5}$ |
| 4,32,20,256 | 0.10683607 | −0.00113318 | $4.62\,10^{-6}$ |
| 5,40,26,512 | 0.10683586 | −0.00113312 | $1.29\,10^{-6}$ |

At fixed 512 steps the middle spatial grid gives $0.10683586$ as well. In the negative-$a$ control on the middle grid with 256 steps, the mean work is $-0.08471727$ and the storage rate $-0.07358536$. Its initial in-plane stress is unchanged. See [three grids](flow.txt) and [controls](controls.txt). Sampled conformation eigenvalues remain positive (minimum above 0.67). Equation (5) closes to roundoff within each Galerkin system, which checks the implementation of the split. The independent endpoint budget (4) has discretization error. These refinement tests are empirical and the allowances of (10) concern the planar approximation, not discretization.

The experiment shows how the three-dimensional return can sustain **growth of a prescribed contrast for a short transient** even when the planar prediction is slightly negative. It does not determine the lifetime, selection, feedback in a specific turbulent filament, or sufficiency of the travelling-wave cycle in the statistically sustained regime. Those parts of PC-743 remain open.
