# Two explicit checks and failure tests

These checks concern [the quadraticity converse](rigidity.md) and [the spectral comparison](spin.md). Both include analytic examples. Only the angular diagonalization in the second program is numerical.

## 1. A deformed sphere with an explicit cubic signal

Use length unit one, $x=\cos\theta$, $P_2=(3x^2-1)/2$. Prescribe support function $1+\eta P_2(x)$ and deficit $v=\epsilon(1+cx)$ with $|c|<1$. For $|\eta|<1/4$ the surface is strictly convex. We use the ratio to **its own** Euclidean mean curvature when prescribing the deficit. Write $[\epsilon^j]\mathcal M$ for a Taylor coefficient, including the factorial divisor. The test gives
$$
 [\epsilon^3]\mathcal M=\frac{2c^2}{375}\eta+O_c(\eta^2). \tag{17}
$$
At any fixed $0<|c|<1$ both signs occur, on the two sides of the sphere. For $c=1/2$ the linear coefficient in (17) is $1/750$.

Here is a derivation by moments of the linear propagator. All averages below are over the unit sphere. In the normalized coordinates of Part I put $y=e^{-t}$ and $\delta=\eta y$. The two principal radii after rescaling are $1+\delta r_i$ with
$$
 r_1=(5-9x^2)/2,\quad r_2=(-1-3x^2)/2,\quad d=r_1+r_2=-4P_2 .
$$
These follow from the two entries of the spherical Hessian of $P_2$ plus $P_2 I$. Thus $\kappa\,d\mu=d\omega$ and $dm=(2+\delta d)d\omega$. On axisymmetric functions the exact densitized negative Laplacian is
$$
 -\partial_x\left[(1-x^2)\frac{1+\delta r_2}{1+\delta r_1}\partial_x\right]
 =-\Delta_\sigma+\delta Z+O(\delta^2),\qquad
 Z=-\partial_x[(1-x^2)(r_2-r_1)\partial_x].
$$
Here $d\omega$ is the ordinary unit area. The estimates for parameter derivatives in Part I extend through the required orders in $\eta$ since every positive-order shape derivative of the normalized coefficients is $O(e^{-t})$, and the constant $u=1$ solves every equation in this family. Thus forcing from differentiating a coefficient contains another decaying factor. Equivalently, the finitely many initial polynomial modes needed below can be differentiated directly by Duhamel with this extra decay. The same estimates give locally uniform second derivatives in $\eta$ for the scalar coefficients in (17).

Put $B_0=(2-\Delta_\sigma)/2$, $A_0=1-\Delta_\sigma$, $J=A_0^{-1}$. The forward generator is $-B$, with
$$
 B=B_0+\delta B_1+O(\delta^2),\qquad B_1=(Z-d B_0)/2.
$$
Write $Q=(2+\delta d)L_t$ in the unit area measure. By differentiating (9) in its starting time,
$$
 \dot Q=B^* Q+Q B-Q-2I .
$$
The star here uses unit area. In (9) all future normalized coefficients from time $t$ at lag $a$ depend on $\delta e^{-a}$, so $Q=2J+\delta Q_1+O(\delta^2)$ on each fixed smooth pair. Consequently in harmonic slots $i,j$, writing $\omega_i=1+i(i+1)/2$,
$$
 (Q_1)_{ij}=-\frac{(B_1^*\,2J+2J B_1)_{ij}}{\omega_i+\omega_j}.
$$
These expansions can be used weakly. In (10) the operator multiplying $V^2$ in unit measure is zero at $\eta=0$. Its coefficient of $\delta$ is
$$
 T_1=A_0(Q_1-dJ)/2+ZJ.
$$
Only the projections of $T_1 1$ on degrees $0,2$ and of $T_1 x$ on degree $1$ enter. Since $Z1=0$, $B_1 1=-d/2$ and $B_1^*1=-B_0d/2$, we have $Q_1 1=(29/35)d$ and $T_1 1=(12/5)P_2$. The diagonal degree-one term of $T_1$ on $x$ is the projection of $Zx/12$, equal to $-2x/5$ by integration by parts. Parity kills the other terms.

Insert the unperturbed $V=y+cxy^2$ in (10). Variations of $V$ multiply the zero operator at the round surface. The factor $e^t$ cancels the $y$ from $\delta$, and division by $8\pi$ contributes $1/2$ with the normalized average. Hence
$$
 \left.\partial_\eta [\epsilon^3]\mathcal M\right|_0
 =\frac{c^2}2\int_0^\infty e^{-5t}
 \left(\frac{12}5\langle P_2 x^2\rangle-\frac45\langle x^2\rangle\right)dt
 =\frac{2c^2}{375}.
$$

**Independent algebra.** [check.py](check.py) integrates the coefficient equations of the original scalar constraint (3) instead of using $Q_1$ or (10). It projects polynomials onto Legendre modes and solves each forced first-order equation including resonances. The ADM coefficient is read from the $y$ term of the mean of $v$ at infinity by (2)–(4). The density correction $\delta d$ there decays and does not contribute. The script substitutes every solution back into its differential equation and initial trace. [Exact output](check.txt).

## 2. Finite, smooth data for the spectral obstruction

In [Part III](spin.md) take $\epsilon=1/10$, $f=1+\cos\theta/2$, and $t=\epsilon/2$ in this paragraph only. Write $X=\cos\theta$, and subtract the constant shift $\epsilon$. The central eigenvalue displacement $\delta=x_{\rm sp}-\epsilon$ of $F_0+tX$ has $|\delta|\le t$ by spectral separation. On the orthogonal complement of constants put $G=F_0|_{\Pi^\perp}$ and $W=(I-\Pi)X\Pi$. Thus $\|G^{-1}\|\le1$, $W^*W=I/3$ and $W^*G^{-1}W=I/6$. The last identity follows either from Part III or by inverting the degree-one block with diagonal $0,-1$ and off-diagonal $\sqrt{2}$.

Schur elimination and the resolvent identity give
$$
 \left|\delta+t^2/6\right|\le\frac{t^2}{3}\frac{2t}{1-2t}.
$$
Indeed the inverse on the complement changes from $G^{-1}$ by operator norm at most $2t/(1-2t)$ and the unperturbed compression of $X$ to constants vanishes. The total perturbation has norm at most $3/20$, so the doublet remains the nearest cluster and $0<x_{\rm sp}<1$. The proof of Part III applies directly. By (8),
$$
 \frac{\mathcal M-E_{\rm sp}}R=-(1-\epsilon)\delta+\delta^2/2-t^2/18
 \ \ge\ \frac{11}{72000}>0.
$$
The same bound separates the continuation masses in the exactly matched pair of Part III, §3. Both profiles satisfy the smallness condition in the filling construction. This bound uses the full operator. [frames.py](frames.py) checks the rational inequalities and, separately, diagonalizes finite angular matrices at three cutoffs. The approximate discrepancy at radius one is $0.00023611$ and the theoretical lower bound is about $0.00015278$. [Output](frames.txt).

## 3. Attempts to falsify the conclusions

* A translated sphere remains round. For a first harmonic the variation of the radius tensor is zero, so the effect in (17) disappears as required.
* A sign-changing formal oscillation need not represent an allowed interior. Part II, §5 transfers the identity from the **open positive cone** by a polynomial identity before using the oscillations. Their derivatives need no common bound in the filling argument.
* A nonsymmetric approximation to $L$ cannot replace $L$ in the commutation proof. Part II only substitutes it after proving a regularizing bound for the error. Equation (15) recovers the entire $T_0$ applied to a fixed function, including low modes.
* The lapse perturbation $u-1$ is a different variable. Even the round law is generally nonquadratic in it. The theorem concerns physical mean curvature at fixed intrinsic geometry.
* Zero scalar curvature need not mean zero gravitational energy. The postulate fixes a family of exterior leaves. Applying it after allowing leaf deformations would conflict with the descent in Chen's result. The spectral discrepancy tests this postulate and cannot refute the full class of spinorial constructions.
