# A uniform transfer theorem for the entire two-level matrix

[Definition and hypotheses](proof.md) · [Optical observer](observer.md) · [A higher-order test](variation.md)

## 1. Why a new estimate is needed

The ingoing optical tensor may contain a shear of order one in area-radius units at null infinity. Even its limiting normalization can therefore differ from that of the Bondi observer. The estimate for a small change of observer does not apply. We prove a comparison uniform in the constant part of the rapidity. Both the scale and the choice of axes matter.

Work on a sphere in an initial comparison frame, with $\epsilon\downarrow0$. Use a symmetric orthonormal frame identification from the unit sphere, its spin lift and the unitary density correction for the area-average inner product. Identify $\Gamma$ with radial Pauli multiplication. Suppose
$$
 \gamma=\omega+O(\epsilon)_{C^1},\quad x,y=1+O(\epsilon),\quad
 Z=O(\epsilon),\qquad
 T=T_0+O(\epsilon)_{H^1\to L^2},\quad T_0=D_\omega-I .
 \tag{1}
$$
Here tensor bounds without derivatives are uniform in unit angular norms. The last estimate follows from the preceding ones by the first-order formula for $T$ in the main proof. Let $U$ include Cartesian constant spinors in this identification. Then
$$
 T_0U=0,\quad U^\dagger U=I,\quad U^\dagger\Gamma U=0,\quad
 U^\dagger T U=O(\epsilon).
$$
The dagger of a column map to a function space includes averaging. The reference pair at zero gives precisely labels 1 and 2 by connecting $D_\omega+\Gamma$ first to $D_\omega$ and then to $D_\omega-I$. On the orthogonal complement the inverse of $T_0$ is bounded $L^2\to H^1$ by the spherical spectrum and ellipticity.

**Transfer theorem.** Evaluate (2)-(4) of the [main proof](proof.md) after any smooth boost $f=c+\eta$ with $c$ constant on the cut and $\|\eta\|_\infty\le C_0\epsilon$. Use polar axes obtained by projecting the boosted Cartesian trials. Then
$$
 M_f/R=U^\dagger TU+O(\epsilon^2).                                 \tag{2}
$$
The constants are independent of $c\in\mathbb R$ and of derivatives of $\eta$. Each actual cut has finite $c$. The exceptional limiting value $|\tanh c|=1$ is never used to invert a weight. The [optical choice](observer.md) satisfies this hypothesis since the mean-zero solution of the divergence equation obeys $\|h_0\|_{W^{1,p}}\le C_p\|Z\|_{L^p}$ for fixed $p>2$. For metrics close to $\omega$ this follows from the round inverse on mean-zero functions in divergence form, absorbing the small change of coefficients and adjusting the mean. Sobolev embedding gives the desired sup bound. Neither optical tensor vanishes identically in (1).

## 2. The spectral argument

Write $G=e^{-f\Gamma/2}$, $C=\cosh c$, $t=\tanh c$. The congruence in the main proof converts the eigenproblem for $T_f$ to
$$
 (T-\lambda W)v=0,\qquad
 W=G^2/C=(I-t\Gamma)e^{-\eta\Gamma},\qquad \lambda=C u.
$$
A $W$-unit vector corresponds to the ordinary unit vector $Gv/\sqrt C$. We have $\|W\|\le2e^{C_0\epsilon}$ and $U^\dagger W U=I+O(\epsilon)$. A uniform bound on the inverse of $W$ would in general be false.

Let $Q=I-UU^\dagger$. For $|\lambda|\le\rho$ small and fixed the compression $A=Q(T-\lambda W)Q$ on $QH^1$ is invertible onto $QL^2$ by a Neumann series uniform in $t$. Put $N=T-\lambda W$ and
$$
 J_\lambda=U-A^{-1}QNU,\qquad
 S(\lambda)=U^\dagger N J_\lambda
 =U^\dagger TU-\lambda I+O((\epsilon+|\lambda|)^2).
$$
Indeed $QNU=O(\epsilon+|\lambda|)$, $J_\lambda-U=O_{H^1}(\epsilon+|\lambda|)$ and $QNJ_\lambda=0$. Also $S=J_\lambda^\dagger N J_\lambda$ is Hermitian and
$S'=-J_\lambda^\dagger W J_\lambda=-I+O(\epsilon+|\lambda|)$.
The derivative of $J_\lambda$ has range in $Q$. Both eigenvalues of $S$ decrease strictly and cross zero within $|\lambda|\le K\epsilon$ for sufficiently large fixed $K$. Thus there are precisely two eigenvalues counted with multiplicity in the full window. Null vectors and multiplicities agree by elimination and self-adjointness of $T_f$. The cuts $\pm\rho/C$ stay in gaps along the boost path $s f$, with $C$ replaced by $\cosh(sc)$. At zero boost the labels agree by continuity from the round reference. Thus the two eigenvalues are the indexed pair. They are also the two nearest zero in absolute value.

Take $W$-orthonormal eigenvectors, allowing unitary rotation within the pair and writing the transformed eigenvalue matrix as $\Lambda$. Denote their columns by $V$, so $TV=WV\Lambda$. In an eigenbasis each vector is $J_\lambda z$. The estimate $J_\lambda^\dagger W J_\lambda=I+O(\epsilon)$ at the roots bounds $z$ uniformly. In any rotated basis, $QV=O_{H^1}(\epsilon)$ and $U^\dagger V$ is unitary up to $O(\epsilon)$ by $V^\dagger W V=I$. Choose the rotation by polar projection of $GU/\sqrt C$ onto the boosted pair. This makes $U^\dagger W V$ positive and $I+O(\epsilon)$, since it equals $U^\dagger V+O(\epsilon)$. Therefore $V=U+O_{H^1}(\epsilon)$ and
$$
 \Lambda=V^\dagger TV=U^\dagger TU+O(\epsilon^2).
$$
The last bound uses $TU=O(\epsilon)$, also on the left by self-adjointness. The proof never divides by the separation of the two selected levels.

## 3. The scale cancels the large boost

For the normalized physical pair $\Psi=G V/\sqrt C$, the determinant-one spin action and the unitary change of area density give
$$
 d=d_*/C,\qquad d_*=\langle|\det V|\rangle_\omega=1+O(\epsilon).
$$
The error follows by the $L^2$ determinant inequality. To see that the ceiling in (1) of the main proof cannot change the limit, take the trace of the observer derivative. Pointwise
$$
 R L_*\ \ge\ |(x e^{f}-y e^{-f})/2|
 \ \ge\ C (|t|-K_1\epsilon)_+,\qquad D/R=\pi+O(\epsilon).
$$
Thus, using $\cosh z\ge 1+z^2/2$,
$$
 (B/C)^2\ge 1-t^2+\frac{(D/R)^2}{2}(|t|-K_1\epsilon)_+^2
 \ge 1+\delta t^2-K_2\epsilon^2                                      \tag{3}
$$
for some fixed $\delta>0$. For example use $(x-y)_+^2\ge x^2/2-y^2$ for nonnegative arguments and $(D/R)^2/4>1$. Consequently $a/C=\min(1/d_*,B/C)=1+O(\epsilon)$ uniformly. The ordered residual cap is inactive by (5) of the main proof. If one signed level is negative only the positive upper label requires checking and the larger singular value dominates it. If both are positive use the two ordered singular values directly. In every case $b_j\ge S_j$ and (4) applies with both corrections zero. At a repeated doublet it gives a scalar. Thus in polar axes
$$
 M_f/R=(a/C)\Lambda-\Lambda^2/(2 C^2),
$$
which proves (2). This estimates the vector in a specific comparison frame, beyond the invariant mass.

## 4. The two fluxes

For completeness we give the comparison-frame calculations following [P, §6](https://github.com/DTitovAI/physics-commons-research/blob/bcc76660ed3994ab31f7df897137fdfdf6a3f246/pc-976-boundary/proof.md). Use $\epsilon=1/r$, $R=r+O(1)$. Changing the comparison trials by $O_{H^1}(\epsilon)$ changes the scaled answer by $O(R\epsilon^2)$ by the same two-sided estimate and an $O(\epsilon)$ polar rotation.

**Spatial infinity.** Take coordinate spheres of an end with $g_{ij}=\delta_{ij}+d_{ij}$, $d=O_2(r^{-1})$, $K=O_1(r^{-2})$ and convergent ADM fluxes. Derivatives in these bounds gain one inverse power of $r$. The slice frame gives (1) by differentiation. In the symmetric Cartesian orthonormal frame use constant spin components $\chi$, $\xi_i=\chi^\dagger\sigma_i\chi$. The spin connection change along $e_a$ is $-\omega_{ij}(e_a)\sigma_i\sigma_j/4$, where $\omega_{ij}(e_a)=(\partial_i d_{aj}-\partial_j d_{ai})/2+O(r^{-3})$. Contracting with $-\sigma_\nu\sigma_a$, the real part of the four-Pauli product is $\delta_{ka}\delta_{ij}-\delta_{ki}\delta_{aj}+\delta_{kj}\delta_{ai}$. The leading integrand for $T/R$ is
$$
 \tfrac14(\partial_i d_{ij}-\partial_j d_{ii})\nu_0^j|\chi|^2+
 \tfrac12(K_{ij}-\operatorname{tr}K\,g_{ij})\nu_0^i\xi_j+O(r^{-3})
$$
with Euclidean normal $\nu_0$. Since $R^2/|S|=1/(4\pi)$, (2) gives $E_{\rm ADM}I-\mathbf P_{\rm ADM}\cdot\boldsymbol\sigma$ in the limit. With $K=+\nabla n$ the momentum convention is minus the flux of $K-\operatorname{tr}K\,g$ divided by $8\pi$.

**Null infinity.** In the [Chen-Wang-Yau coordinates, (1.1)](https://arxiv.org/pdf/1002.0927) write the metric as
$$
 -UV\,du^2-2U\,du\,dr+g_{ab}(dx^a+W^a du)(dx^b+W^b du).
$$
Here $U,V,W$ are metric coefficients. Near the cut assume the Bondi area gauge $\det g=r^4\det\omega$, $r^{-2}g=\omega+C_{ab}/r+O(r^{-2})$ in components, $U=1+O(r^{-2})$, $V=1-2m/r+O(r^{-2})$, $W=w/r^2+O(r^{-3})$, with two angular derivatives and a scaled radial derivative. Put $\ell=\partial_r$, $k=2(\partial_u-W^a\partial_a-(V/2)\partial_r)/U$, $n=(\ell+k)/2$. Taking area derivatives and the normal connection gives
$$
 x=1,\quad y=(V+r\operatorname{div}_\omega W)/U,\quad
 Z_a=(\partial_a U-g_{ab}\partial_r W^b)/(2U).
$$
Thus $R=r$, $y=1+(-2m+\operatorname{div}_\omega w)/r+O(r^{-2})$, $Z=w^\flat/r+O(r^{-2})$. The angular Dirac variation on a Cartesian spinor has zero real expectation. Its frame term contracts the trace-free $C_{ab}$ with $c_a\nabla_b^\omega\chi=-c_ac_b\chi/2$ and the connection variation is a real combination of the skew-Hermitian $c_ac_1c_2$. For $p=\omega_{\rm pos}\cdot\xi$ with $\omega_{\rm pos}$ the unit position, (2) gives the quadratic form
$$
 \left\langle (2m-\operatorname{div} w)(|\chi|^2-p)/2+
                        w\cdot\nabla p/2\right\rangle_\omega
 +O(1/r)|\chi|^2 .
$$
The shift terms cancel by parts. Polarization gives the Bondi-Sachs matrix $\langle m(I-\omega_{\rm pos}\cdot\boldsymbol\sigma)\rangle_\omega$. The shear entering the optical rule was unrestricted by the argument. The asymptotic expansion and the cut frame are essential hypotheses.
