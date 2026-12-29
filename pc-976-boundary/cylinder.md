# Cylindrical calibration of two spectral prescriptions

This conditional physical test for [PC-976](https://openrsi.foundation/openrsi-physics/#commons/p/PC-976) asks if the mass per unit length of a translationally symmetric cylinder is independent of the arbitrary period used to close it. Agreement with a specified cylindrical reference is an **additional** criterion. The posted problem does not prescribe it.

The normalization of the [one-component prescription](https://github.com/DTitovAI/physics-commons-research/blob/17b3f710bcb89c0347e5388fb3f94de7217231dd/pc-976/proof.md) and the shear coefficient of the [normal-observer functional](observers.md) for the [two-component prescription](proof.md) are different questions.

## 1. Independent observable and exact test geometries

On a smooth polarized Einstein–Rosen vacuum cylinder use
$$
 ds^2=e^{2(\gamma-\psi)}(-dt^2+d\rho^2)+\rho^2 e^{-2\psi}d\phi^2+e^{2\psi}dz^2,
\qquad
 \psi_{tt}=\psi_{\rho\rho}+\psi_\rho/\rho,
$$
$$
 \gamma_\rho=\rho(\psi_t^2+\psi_\rho^2),\qquad
 \gamma_t=2\rho\psi_t\psi_\rho,\qquad\gamma(t,0)=0.
$$
The two derivatives in $\gamma_\rho$ use the same normalization of the Killing directions. The proper time of a static boundary observer is $e^{\gamma-\psi}dt$. At a zero of $\mathcal C_t$ the vanishing also holds in that observer's proper time. The second constraint also follows by differentiating the integral of the first and using the radial wave equation. See [Gonçalves, (32)–(33)](https://arxiv.org/pdf/gr-qc/0212125#page=7). Use period $2\pi$ for $\phi$ and identify $z$ with period $l_0>0$ without twist. A constant $t$ slice inside any orbit torus is a smooth compact solid torus for regular data. Use the spin structure antiperiodic on the meridian, periodic axially. Write
$$
 r=\rho e^{-\psi},\quad l=l_0 e^\psi,\quad R^2=rl/2,\quad \kappa=e^{-\gamma}.
$$
Here $l$ is the proper length of the axial period at the surface. We compare $b=m/l$ with a fixed reference on the **lifted cylinder**, equivalently the difference of mean curvatures for two product cylinders. The reference filling is a flat disk times a circle with the same $r,l$ and the specified meridian. With $s=e^{\psi-\gamma}\partial_\rho$, $n=e^{\psi-\gamma}\partial_t$, we have $H_0=1/r$, $H=\kappa/r$ and $\operatorname{tr}_S K=0$. Thus
$$
 b_*=\frac{1}{8\pi l}\int_S(H_0-H)\,dS=\frac{1-\kappa}{4}.
$$
This is the cylindrical Brown–York value in the boundary length normalization of [Gonçalves (51)–(52)](https://arxiv.org/pdf/gr-qc/0212125#page=10). No global isometric embedding of a flat compact torus in Euclidean three-space is being asserted.

One can express this particular calibration through [Hayward (9)](https://arxiv.org/pdf/gr-qc/9909070#page=3). The specific length there is $e^\psi$ and the areal coordinate is $\rho$. Thus the modified cylindrical energy per specific length is
$$
 \mathcal C=(1-\kappa^2)/8=b_*-2b_*^2,\qquad
 \mathcal C_\rho=\tfrac14\kappa^2\rho(\psi_t^2+\psi_\rho^2),\quad
 \mathcal C_t=\tfrac12\kappa^2\rho\psi_t\psi_\rho .
$$
Imposing these balance equations on $b-2b^2$ with regular-axis value zero and $0\le b\le 1/4$ fixes $b=b_*$. The nonlinear conversion is essential. A choice of physical reference or conversion is extra input. The period-independence argument in [the selection theorem](selection.md) also works without assuming a numerical reference for the cylinder.

**Realization lemma.** At $t=0,\rho=1$ fix $\psi=0$, any two finite numbers $\psi_\rho,\psi_t$ and any $\gamma_*>0$. Smooth radial Cauchy data give all these values. Prescribe the two derivatives with cutoffs in a sufficiently narrow interval about 1. Integrate the radial derivative with the value fixed at 1. The integral of $\rho(\psi_t^2+\psi_\rho^2)$ from 0 to 1 can be made smaller than $\gamma_*$. A disjoint interior bump in $\psi_t$ then fills the difference by scaling its squared norm. The data are constant in $\psi$ with zero velocity near the axis, and can be continued smoothly outside. The smooth radial wave evolution and the constraints give the required vacuum region. The period $l_0$ remains free.

## 2. First prescription and the impossibility of a local scalar fix

For (2) in the original paper $A=B=\kappa/r$, $Z=0$ and the bottom two eigenvalues of $D^*D$ in the physical metric equal $1/(4r^2)$ by the chosen spin structure. Hence
$$
 m_s=R^3(1-\kappa^2)/(8r^2),\qquad
 m_s/l=(R/(2r))\mathcal C.
$$
This depends on the closing period even at fixed lifted geometry and $\gamma>0$. Multiplying its norm $N$ by a positive local scalar $d$ constant on each homogeneous torus divides the mass by $d$. Even this freedom cannot enforce $b_*$ on all these examples if $d$ sees only the local boundary data, their tangential derivatives and $R$.

Use the realization lemma at $\rho=r,\psi=0$ with $\psi_\rho=1/(2r),\ \psi_t=0$ by rescaling the wave coordinates. Take $R=1$, $l_0=2/r$ and
$$
 (r,\kappa)=(1,1/2)\quad\hbox{or}\quad(1/2,1/4).
$$
Both flat tori have identical local surface geometry, parallel principal forms $h=I/4,\ K_T=0$ in endomorphism notation and $Z=0$. All relevant tangential derivatives vanish. Yet $d=(m_s/l)/b_*=R(1+\kappa)/(4r)$ must be $3/8$ and $5/8$ respectively. Matching $\mathcal C$ directly would also require unequal factors. The obstruction excludes only local scalar multipliers of that one-component norm. Global information such as a marked cycle length, different operators or anisotropic norms are outside it.
## 3. Two-component prescription and an exact criterion

In the notation of [O1–O3](observers.md), $X,Y$ are the dimensionless two null forms, $X_0,Y_0$ their trace-free parts, $x,y$ their half-traces. The meridian and axial directions diagonalize them. Write $d_\pm=\rho(\psi_\rho\pm\psi_t)$. Differentiating $\log r,\log l$ along $s\pm n$ gives
$$
 X=R(\kappa/r)\operatorname{diag}(1-d_+,d_+),\quad
 Y=R(\kappa/r)\operatorname{diag}(1-d_-,d_-),\quad Z=0,
$$
$$
 x=y=R\kappa/(2r),\quad p=xy,\quad
 s_+=|X_0|^2=2p(1-2d_+)^2,\quad s_-=|Y_0|^2=2p(1-2d_-)^2.
$$
For a homogeneous nonnegative scalar weight $u$ multiplying the last term of (O2), strict convexity and translation invariance give a constant minimizing boost
$$
 e^{4f}=\frac{2p+u s_-}{2p+u s_+}.
$$
The choice $u=0$ is understood here on a surface with positive traces. The treatment at zero traces is in [the selection theorem](selection.md). For the full operator (1) the Fourier blocks have eigenvalues
$$
 -a\cosh f\ \pm\sqrt{\nu_{jn}^2+a^2\sinh^2 f},\quad
 a=\kappa/(2r),\quad
 \nu_{jn}^2=(j+1/2)^2/r^2+(2\pi n/l)^2,\quad j,n\in\mathbb Z.
$$
For $0<\kappa<1$ no eigenvalue crosses zero when turning on the two diagonal entries together, since $\nu_{jn}^2>a^2$. The reference connects to the intrinsic Dirac operator across a gap by anticommutation of grading with that operator. Thus the two signed levels of the index prescription are both the positive eigenvalue at $\nu=1/(2r)$. They are also the two smallest absolute eigenvalues, so the residual bound (5) does nothing. The case $\kappa=1$ follows by continuity. Since $R^2/l=r/2$, one obtains
$$
 b(f)=\frac14\left(\sqrt{1+\kappa^2\sinh^2 f}-\kappa\cosh f\right)
     =\frac{1-\kappa^2}{4(\sqrt{1+\kappa^2\sinh^2 f}+\kappa\cosh f)}.
$$
At $\gamma>0$ this has its unique maximum $b_*$ at $f=0$. Thus calibration is equivalent to
$$
 u(s_--s_+)=0.
$$
Uniqueness here concerns constant boosts, as selected by (O2) on homogeneous surfaces. For $\gamma=0$ the mass vanishes for all these boosts.

**Selection theorem within a class.** Suppose $u=u(x,y,s_+,s_-)$ is continuous, nonnegative and invariant under $(x,y,s_+,s_-)\mapsto(e^v x,e^{-v}y,e^{2v}s_+,e^{-2v}s_-)$. Then agreement on *every* polarized cylinder above forces $u=0$ throughout $x,y>0$. Indeed prescribe $p>0$ freely by $l_0$ at $r=1$ and any fixed $0<\kappa<1$. At fixed $p$ the period has now been fixed. The realization lemma lets the two squares in the shear norms take arbitrary nonnegative values independently. Unequal values force $u=0$, continuity treats equality, and a constant boost transports this to any positive $x,y$ with that product. Conversely zero weight works throughout the test family. The result also holds for $u$ continuous on the entire physical input family when restricted just to its realized homogeneous data. Extrapolation to other geometries uses the four-scalar assumption.

Even a weaker test suffices if one requires $u(1,1,s_+,s_-)=0$ as for the original two weights. Vary the closing period on the same lift until $p=1$. This makes $b=b_*$, so independence of the period gives the calibration on that lift. Alternatively, for any four-scalar weight continuous at the origin, period independence alone forces it to be constant on the positive sector. For fixed $d_\pm$ with distinct shear squares, $|f|$ is strictly increasing in $u$ by the displayed ratio. As $l_0$ tends to zero its arguments tend to the origin. Every such constant value of $u$ must therefore equal $u(0,0,0,0)$.

Continuity now rules out simultaneous exact calibration and the old sufficient requirement of strictly positive weight wherever $xy=0$. Indeed take positive equal traces approaching zero at fixed $s_+,s_-$, using successively narrower collars if needed. Even the path with both shears tending to zero suffices. For real analytic weights on a connected open parameter domain containing the positive interior the identity theorem extends vanishing there to the whole domain. More general rules depending on extra geometry are beyond the selection theorem.

## 4. Two falsification tests

**A zero-flux evolution.** Take $\psi=t/2$, $\gamma=\rho^2/8$. This smooth vacuum solution is used on a finite region. On $\rho=1$ set $l_0=2e^{1/4}$, giving $p=e^t/4$, $s_+=0$, $s_-=8p$ and $\kappa=e^{-1/8}$. There is no radial flux, $\mathcal C_t=0$ and $b_*$ is constant. But
$$
 w=\frac{(1-p)^2}{1+(1-p)^2+8p^2},\qquad e^{4f}=1+4u .
$$
Between $t=0$ and $t=\log 2$, $w$ decreases from $3/11$ to $1/13$. Both $u=w$ and $u=w/2$ give strictly increasing $b(f)$ between these endpoints. The same holds for their $b-2b^2$. This compares densities per proper boundary length. The total proper length varies. No universal conservation law for every possible definition of mass is presumed.

**The very same boundary data as in [the earlier ambiguity example](examples.md).** There $r=1,l=2$ and $X=\operatorname{diag}(5/8,1/8)$, $Y=\operatorname{diag}(3/8,-1/8)$, $Z=0$. A constant boost by $-\log(3)/2$ makes the half-traces equal to $\sqrt3/8$. Use the realization lemma at $\rho=1$ with
$$
 \psi=0,\quad l_0=2,\quad\gamma_*=\log(4/\sqrt3),\quad
 \psi_\rho=-1/6,\quad\psi_t=1/3 .
$$
Then $d_+=1/6$ and $d_-=-1/2$. Substitution gives exactly those two boosted matrices and the identical intrinsic metric, connection and spin structure. The two interiors and their subsequent evolutions can differ. In particular we do not transfer any evolution equation from one filling to the other. Any boost-invariant prescription using just those boundary data and satisfying the cylindrical calibration has to assign
$$
 m_*=(1-\sqrt3/4)/2=0.28349364905\ldots .
$$
Both previous weights yield less, approximately $0.28060460449$ and $0.28227369602$. This gives a test with a fixed value on the original example, conditional on the independent physical criterion. It does not assert a universal choice among all quasi-local masses.

[Trace-only reduction and limitations](selection.md) · [checks](verify.py)
