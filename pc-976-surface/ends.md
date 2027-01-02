# Both components of the flux and both asymptotic regimes

[Definition](proof.md) · [Two-level comparison and sign conventions](optical/limits.md)

## 1. Two changes that might spoil the limit

The optical normalization of the ingoing shear can change the constant part of the rapidity by order one at null infinity. A bound on energy alone would not exclude the loss of a dipole in the last projection. We prove the matrix estimate for the final rule, with errors taken in fixed comparison axes.

Use round-topology cuts with $R=r+O(1)$, $\epsilon=1/r$ and a comparison frame in which
$$
 \gamma=\omega+O_{C^2}(\epsilon),\quad
 x=1+O(\epsilon),\quad y=1+O(\epsilon),\quad Z=O(\epsilon).
$$
The last bounds are in uniform angular norms. Trace-free parts of the two optical tensors need no smallness. Area is normalized to $4\pi$ for $\gamma$. In the symmetric spin identification and density convention of [the transfer theorem](optical/limits.md), let $U$ be the constant pair and $T$ the **comparison** operator. The optical boost is $f=c+\eta$ with $\|\eta\|_\infty=O(\epsilon)$ by the mean-zero divergence equation. Write $C=\cosh c$. The comparison axes are the polar projection of $\exp(-f\Gamma/2)U/\sqrt C$ onto the doublet. They do not depend on the target flux.

By [the Schur reduction, §§1–3](optical/limits.md), for a fixed $\rho>0$ the only levels in $(-\rho/C,\rho/C)$ are the selected doublet, with $|u_j|\le K\epsilon/C$. In these axes the raw matrix $Q$ with readings $q_j$ satisfies
$$
 Q=U^\dagger TU+O(\epsilon^2),\qquad \|Q\|=O(\epsilon).             \tag{7}
$$
There is one spin structure and both singular value caps are inactive since the two levels are nearest zero in absolute value. We use the proof there just before its extra transport ceiling. Indeed $d=d_*/C$ with $d_*=1+O(\epsilon)$, so for the present gain $a/C=1/d_*=1+O(\epsilon)$. In its notation the raw matrix is $\Lambda/d_*-\Lambda^2/(2C^2)$. In particular the reduction uses an upper bound for the weight in the generalized eigenproblem, not for its inverse. This distinction permits arbitrary finite $c$ depending on the cut.

In the final observer, the half trace of the time form in radius units equals $(e^f x-e^{-f} y)/2=\sinh c+O(C\epsilon)$. Thus $a_0/C=1+O(\epsilon)$ uniformly. We have $\delta\ge(\rho-K\epsilon)/(2C)$ and $r$ in (4) of the definition (the scalar baseline, denoted $r_{\rm base}$ here to avoid the radius) satisfies $|r_{\rm base}|=O(\epsilon)$. Indeed the argument in each slot lies between $0$ and $u_j$ if $u_j\ge0$ and equals $u_j$ otherwise. Since $a_0\min(\delta,d)$ is bounded below by a fixed positive constant, the first projection is strictly inactive for all sufficiently large cuts, including when $C$ grows without bound.

## 2. The optical radius is sufficient to first order

Let $\bar q=\mathrm{tr}(Q)/2$ and put $k=(x+y)/2$ in the comparison frame. We claim
$$
 c_*=1,\qquad b_*\ge\langle xy\rangle=1-2\bar q+O(\epsilon^2).    \tag{8}
$$
Positive Gaussian curvature and Gauss–Bonnet give the first assertion. The product $xy$ is pointwise boost invariant. The half trace has absolute value bounded by the Hilbert–Schmidt norm divided by $\sqrt2$. Cauchy–Schwarz in the co-closed frame now gives the inequality. To prove the equality, on the constant pair the normalized half trace of $T$ is $1-\langle k\rangle+O(\epsilon^2)$. The time and connection terms are traceless to first order, in fact exactly so using the same pointwise spin frame for both columns. The change of the density against $k-1=O(\epsilon)$ costs $O(\epsilon^2)$. For clarity, the half trace of the intrinsic Dirac compression on the area-normalized sphere is $1+O(\epsilon^2)$. In symmetric frame identification its variation on Killing spinors contracts the inverse-frame change $-h_{ab}/2$ with $c_a\nabla_b\chi=-c_ac_b\chi/2$, giving $-\langle\mathrm{tr}_\omega h\rangle_\omega/4$ for $h=\gamma-\omega$. The connection and density derivative terms have zero real part (real combinations of skew Clifford matrices). The mean trace is $O(\epsilon^2)$ by fixed area. Smooth dependence of the coefficients on metric and first derivatives bounds the remainder. Apply (7) and use $xy=1+2(k-1)+(x-1)(y-1)$.

Since $|Q-I/2|_2^2=1/4-\bar q+|Q|_2^2$, the projection distance is
$$
 (|Q-I/2|_2-b_*/2)_+=O(\epsilon^2).
$$
The traceless part enters the squared norm only at second order. Consequently
$$
 M/R= U^\dagger TU+O(\epsilon^2)                                \tag{9}
$$
as a full Hermitian matrix. There is no division by the momentum or the mass. The result includes zero and null limiting vectors.

## 3. Identification of the two limits

Use the spatial and null hypotheses and the flux derivations in [§4 of the supporting calculation](optical/limits.md). Explicitly, on coordinate spheres of an asymptotically Euclidean slice with $g-\mathrm{Id}=O_2(r^{-1})$, $K=O_1(r^{-2})$ and convergent ADM integrals, the normalized angular metric and traces satisfy §1. In the symmetric Cartesian spin frame, the Pauli product gives one quarter the spatial metric flux and one half the extrinsic-curvature flux in the unscaled boundary integrand. Multiplying the average by $R^2$ gives the factors $1/(16\pi)$ and $1/(8\pi)$. With $K=+\nabla n$ the momentum is defined with a minus sign against the flux of $K-\mathrm{tr}K\,g$. This yields $M\to E_{\rm ADM}I-\mathbf P_{\rm ADM}\cdot\boldsymbol\sigma$. The difference between unitary comparison frames close by $O_{H^1}(\epsilon)$ does not change the limit because $T_0 U=0$ and $TU=O(\epsilon)$.

At a fixed retarded time use smooth Bondi area coordinates with the coefficients $U_B=1+O(r^{-2})$, $V=1-2m_B/r+O(r^{-2})$, $W=w/r^2+O(r^{-3})$ and $\gamma=\omega+C_{AB}/r+O(r^{-2})$, with two angular and one scaled radial derivative as in the supporting calculation. The determinant constraint is exact. Then $x=1$, $y=(V+r\,\mathrm{div}_\omega W)/U_B$ and $Z=w^\flat/r+O(r^{-2})$. No small-news assumption enters. For a constant spinor $\chi$ let $p=\omega_{\rm pos}\cdot(\chi^\dagger\boldsymbol\sigma\chi)$. Formula (9) and the angular connection calculation give
$$
 \chi^\dagger M\chi=\langle(2m_B-\mathrm{div}\,w)(|\chi|^2-p)/2+
 w\cdot\nabla p/2\rangle_\omega+O(1/r).
$$
The $w$ terms cancel by integration by parts. Polarizing gives $\langle m_B(I-\omega_{\rm pos}\cdot\boldsymbol\sigma)\rangle_\omega$ in the limit. These are limits along the stated sphere families, with the comparison axes transforming accordingly when an asymptotic frame is changed. No convergence assertion for arbitrary distorted exhaustions is made.
