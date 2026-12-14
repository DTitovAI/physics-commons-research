# One physical trial field excludes the separated Couette certificate for every real Re ≥ 500.89

Denis Titov · Independent researcher · AI-assisted mathematical submission draft  
[OpenPhysics Problem 39](https://openrsi.foundation/openrsi-physics/#task-couette-global-stability) · Partial result for independent review

## 1. Statement

For the period $L=1659/1000$, full gap and full velocity difference, we give a uniform obstruction to a **sufficient condition** for global stability. It applies when unresolved forces are independently bounded by a linear-in-tail norm and a strain bound times the squared tail norm. The assumptions are given below. It does not assert fluid instability at any Reynolds number. It supplies no positive stability certificate, checker score or answer at 400.

[Benedict Irwin, § “An interval result at high Reynolds number”](https://github.com/BenedictIrwin/openphysics-couette-stability/blob/7265e33998f3218d916da64cdb35d3b6a1ebb091/obstruction/README.md) gives the stationary obstruction in this relaxation, numerical coverage of integers 400–1037 on two grids, and an interval proof for all real Reynolds numbers from 1038 up. His pure resolved mode uses a tail-to-mode squared norm ratio greater than one. Here a fixed physical trial field is projected onto each selection. We pay for its discarded part from the tail budget and estimate only its residual nonlinear forcing. The needed surplus in squared norm is less than one quarter in the normalization below. There is no reconstruction of energy eigenvectors, no mode-list enumeration and no interpolation between sampled Reynolds numbers.

**Theorem.** Write $R=\mathrm{Re}$. Under the following separated bounds, no choice of at most **41 real resolved amplitudes** admits a strict Lyapunov decrease certified by those bounds at any real $R\ge500.89$. In particular the result applies at the 40-amplitude cap in the mathematical formulation described by Irwin. It applies also to conforming Ritz discretizations satisfying the trial-space inclusion in Section 4. Conversely, [the selection-independent criterion](converse.md) used in this proof cannot work at or below 500.88 for the 40-mode cap, even allowing arbitrary trial fields. We do not claim bit-level equivalence with any floating-point implementation.

Work on the periodic strip $-1/2\le y\le1/2$, with solenoidal no-slip perturbations to $(y,0)$. Inner products below **average** over the horizontal period and integrate in $y$. Multiplying the measure by $L$ rescales every energy and quadratic force pairing by the same factor. Define
$$
 G_R(v)=-\int v_1v_2-R^{-1}\int|\nabla v|^2,\qquad
 N_e(v)=\int v^\top S_e v,\qquad S_e=(\nabla e+\nabla e^\top)/2 .
$$
The nonlinear force tested by $e$ equals $N_e$ by integration by parts. For orthonormal resolved tests $e_i$ let $P$ be their orthogonal projection. Each test has a single positive streamwise frequency, or is a mean horizontal shear proportional to $\sin(j\pi(y+1/2))$, $j\ge1$. Within a positive frequency the shape and phase are arbitrary. Assume an energy-orthogonal splitting in the full space or an ambient conforming trial space, so
$$
 G_R(v)=G_R(Pv)+G_R((1-P)v),\qquad
 G_R(b)\le\kappa\|b\|_2^2\quad(b\perp\operatorname{ran}P).
$$
Energy eigenmodes have this property. A conforming Ritz splitting only needs it within the ambient trial space.

Let $a$ be the coordinates of the resolved field $A$, $Q$ the tail squared norm and $f_i(a)=L_i(A)+N_{e_i}(A)$, where $L_i$ is the linear Couette force pairing. Thus $a\cdot f=G_R(A)$. The test for decrease majorizes the derivative for all choices in
$$
 \dot a_i=f_i(a)+\Theta_i,\qquad
 \tfrac12\dot Q=\kappa Q-a\cdot\Theta,\qquad
 |\Theta_i|\le \sqrt Q H_i(a)+C_iQ,                                   \tag{1}
$$
where $C_i\ge\sup\|S_{e_i}\|_{\rm op}$ and
$$
 |L_i(b)+2\int b^\top S_{e_i}A|\le \|b\|_2 H_i(a)
$$
on the orthogonal tail. This includes majorizing each force term separately by absolute values and Young inequalities, with nonnegative residual allowances. A nonnegative $\kappa$ already rules out strict decay at $a=0,Q>0$ for the standard test with $V_Q\ge0$. Even without that hypothesis, a positive definite differentiable $V$ vanishing at the origin has $V_Q(0,Q)>0$ somewhere on the positive axis. Take $\Theta=0$ there. Thus we need only consider $\kappa<0$.

## 2. Projection lemma

Suppose a single field $v$ in the ambient space satisfies, for $K,B>0$,
$$
 -K\le\kappa<0,\qquad G_R(v)> KB,\qquad
 |N_{e_i}(v)|\le B C_i\quad\hbox{for all possible tests}.              \tag{2}
$$
Scale $v$ by a large finite $T>0$. Set $A=P(Tv)$, $b=(1-P)(Tv)$ and $Q=G_R(A)/(-\kappa)$. Energy orthogonality gives the surplus
$$
 Q-\|b\|^2\ \ge\ T^2 G_R(v)/(-\kappa)\ \ge\ T^2 G_R(v)/K>T^2 B .        \tag{3}
$$
Expand the force at $Tv=A+b$ to get
$$
 |f_i(a)|\le T|L_i(v)|+T^2 B C_i+\|b\|H_i(a)+C_i\|b\|^2 .
$$
Every $C_i$ is positive since a strain-free periodic no-slip test is zero. There are only finitely many retained tests, so choose $T$ large enough to absorb all the linear terms in the strict margin in (3). Then $|f_i(a)|\le\sqrt Q H_i(a)+C_i Q$. Setting $\Theta=-f$ in (1) makes **both** derivatives zero at a nonzero state. This last stationary argument is Irwin's. The independent choice of forces is essential. A physical tail need not realize these values.

## 3. A uniform bound on nonlinear tests

Let $k=2\pi/L$ and take the physical stream function
$$
 \psi(x,y)=\sqrt2\operatorname{Re}(e^{ikx}F(y)),\qquad v=(\psi_y,-\psi_x).
$$
Use Legendre polynomials $P_j$, in the convention $P_j(1)=1$. Put
$$
 F(y)=(1-4y^2)^2\sum_{j=0}^{23}10^{-9}c_j i^{j\bmod 2} P_j(2y).
$$
Here the integers in increasing order are
```text
-216540823 -463063166 166619674 -165911360 102068900 54517358
-20573460 3415419 -8192622 -4931779 1649177 475193 211670 146734
-99367 -28486 6193 -2452 2328 1180 -523 -86 -4 -33
```
Set $H=\operatorname{Re}(i F'\overline F)$, so the mean of $v_1v_2$ is $kH$. The growth is
$$
 G_R(v)=-k\int H-\frac1R\int(|F''|^2+2k^2|F'|^2+k^4|F|^2).
$$
Only the mean and second harmonic can receive quadratic forcing. For a mean shear the ratio to its maximum strain is
$$
 \left|2k\int H(y)\cos(j\pi(y+1/2))\,dy\right|.
$$
For a second harmonic write the test stream function as $\operatorname{Re}(e^{2ikx}g(y))$ with complex clamped $g$. Its maximum strain is at least $2k\sup|g'|$ from its first diagonal entry. The horizontal average in the force gives
$$
 N_e(v)=\tfrac12\operatorname{Re}\int
 [-2ik(F'^2+k^2 F^2)\overline{g'}-ik FF'(\overline{g''}+4k^2\overline g)]
 =\tfrac12\operatorname{Re}\int ik(FF''-F'^2)\overline{g'} .
$$
The second equality follows by integration by parts on the last two terms. Since $\int g'=0$, we can add any complex constant inside the parenthesis. There is an extra constraint near each wall. The off-diagonal entry gives $|g''+4k^2g|\le 2C_e$ with $C_e=\sup\|S_e\|_{\rm op}$. The initial data $g=g'=0$ at the nearer wall and the cosine integral formula for the derivative give $|g'|\le2C_e d$, with $d=1/2-|y|$. Combining the diagonal and off-diagonal estimates gives
$$
 |N_e(v)|/C_e\ \le\ \tfrac14\int \min(1,4kd)|FF''-F'^2+0.64| .
$$
This bound is uniform over all second-harmonic wall shapes.

## 4. Certificate at a single endpoint

Take $K=0.755737$ and $B=0.161952$. The accompanying rational calculation verifies

* $G_{500.89}(v)>0.1223959030$ and $G_{500.89}(v)-KB>0.00000278$.
* The mean tests through index 16 have ratios at most $0.161950865$. For all higher indices the squared bound $4k^2\int |H'|^2/(17\pi)^2<0.003994$ follows by integration by parts.
* The second-harmonic bound is below $0.157668$.

It remains to force $\kappa\ge-K$. On each harmonic $n=1,\ldots,5$ take the clamped basis above through $j=17$ with the same even-real, odd-imaginary convention, and its quarter-period translate at that frequency. Each pair of sectors is orthogonal for both energy forms, since all matrix entries in the complex phase convention are real by parity. At frequency $h=nk$ the real quadratic form on shapes $F$ is
$$
 -h\int H+K\int(|F'|^2+h^2|F|^2)
 -(500.89)^{-1}\int(|F''|^2+2h^2|F'|^2+h^4|F|^2).
$$
The positive inertia in one sector is respectively $5,4,4,3,2$. Add the first six mean sine modes, since $36\pi^2/500.89<K$. Thus $G_{500.89}+K\|\cdot\|^2$ is positive on a subspace of dimension at least $2(5+4+4+3+2)+6=42$. At least one nonzero vector there is orthogonal to all retained tests. Every growth form increases with $R$, hence both (2) and this dimension argument continue to hold at every $R\ge500.89$, independently of the selection. This proves the theorem. For Ritz versions the ambient space must include the stated trial field and these finite inertia spaces.

## 5. How to check the rational calculation

Run [verify.py](verify.py) with Python 3.9 or later, assertions enabled. The [output](checks.txt) uses integer endpoints in units of $10^{-10}$. All polynomial integrals use fractions. Machin's formula and alternating series enclose $\pi$, and interval arithmetic rounds outwards on a $10^{-110}$ grid. Symmetric elimination without pivoting counts the signs of the diagonal pivots, each separated from zero. For a polynomial $p$, integrating the mean cosine test twice yields a boundary term $[p'\cos]/(j\pi)^2$ minus the same cosine test on $p''$ divided by $(j\pi)^2$. This recursion terminates. To bound the second harmonic, integrate the squared polynomial modulus exactly on 512 equal wall cells, take the upper square root of the cell mean by integer arithmetic, multiply by an upper bound for the weight on the cell using $4k<15.15$, and average. This is Cauchy–Schwarz within each cell. No sampled maximum is used.

The theorem addresses the relaxed mathematical test. Tighter coupled force estimates, different tests and larger resolved spaces are outside the exclusion. See [sources and scope](sources.md).
