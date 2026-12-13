# A projected stiffness estimate for stable loaded profiles

This appendix to [the large-load proof](loads.md) reproduces the required background condition and operator estimates from the companion PC-723 work by the same contributor. All operators use the [material notation and Wiener algebra](coordinates.md). Write $\operatorname{cof}D=(\operatorname{tr}D)I-D^T$ in two dimensions.

Let $A$ be a smooth symmetric uniformly positive matrix field with $\operatorname{div}A=\nabla p_0$. For a positive integer $N$ use $A_N(a)=A(Na)$, $p_N(a)=p_0(Na)$. Fix a set of such dilations. Assume a uniform stiffness bound on divergence-free gradients $J$,
$$
 \int J:\mathcal T_N(J)\ge \lambda_0\int |J|^2,\qquad
 \mathcal T_N(J)=J A_N-p_N\operatorname{cof}J,\qquad \lambda_0>0 .      \tag{1}
$$
The integrals use real matrices. The symmetric form extends as a Hermitian form on complex fields. A constant change of pressure has no effect, since cofactor rows of gradients have zero divergence.

A concrete class valid at **every** dilation consists of $A=L+fI$ with symmetric divergence-free $L\ge l I$, $f\ge b$, $l,b\ge0$ and $l+b>0$. Indeed use $p_0=f$. On trace-free matrices the contribution from $f$ is $2f|\operatorname{sym}J|^2$ and $2\int|\operatorname{sym}J|^2=\int|J|^2$ for divergence-free gradients. Thus (1) holds with $\lambda_0=l+b$. Neither the oscillation of the scalar nor the condition number of a fixed background has to be small.

## 2. Two uniform operator estimates

### 2.1. A Stokes solve near the identity

Use the notation of (A2). For $\|D\|$ small define $\mathcal P_D W=J$ by the system for a mean-zero row gradient $J$ and scalar $\pi$ of mean zero
$$
 -\operatorname{div}(JBB^T)+\operatorname{div}(\pi B^T)
 =-\operatorname{div}W,\qquad \operatorname{tr}(JB)=0.            \tag{4}
$$
Here and below derivatives without a spatial subscript in the pulled-back equations are in $a$. At $D=0$, $\mathcal P_0=\Pi$. For a convenient extension off the volume constraint use $B^T=I+\operatorname{cof}D$ throughout (4), which agrees with $F^{-T}$ on the constraint. This ensures that $\operatorname{tr}(JB)$ has mean zero by the cofactor identity. At zero deformation the system with a prescribed mean-zero trace is invertible. On each nonzero Fourier mode the transverse part is given by $\Pi$, the longitudinal part by the trace and the pressure by the longitudinal momentum equation. All multipliers from $W$ and trace to $J,\pi$ are bounded, since a divergence is paired with an inverse derivative. Equivalently apply the inverse derivative to the first equation and work in the Wiener norm for all quantities.

The changes from the flat operator have norm $O(\|D\|)$ by the algebra inequality. The Neumann series defines an analytic family with
$$
 \|\mathcal P_D-\Pi\|\le C\|D\|,\qquad
 \|\mathcal P'_D[H]\|\le C\|H\|.                                \tag{5}
$$
These are operator norms. All derivatives needed locally are uniformly bounded. In particular $\mathcal P_D(B^T)=0$.

### 2.2. Uniform decay on the projected Wiener space

On the range of $\Pi$ define $\mathcal A_N=\Pi\mathcal T_N$. We claim
$$
 \|e^{-\sigma\mathcal A_N}\|\le C e^{-\lambda_0\sigma/2}
 \quad(\sigma\ge0)                                               \tag{6}
$$
in the Wiener norm. An $L^2$ gap alone cannot simply be used as a Wiener norm bound. Here is a proof of the additional step.

In Fourier indices $j\in\mathbb Z^2$ the matrix connects only a single residue class modulo $N$ at a time. The block connecting $i$ to $j$ has norm bounded by $b_{(j-i)/N}$ there, where $\sum_m (1+|m|^2)b_m<\infty$ independently of $N$, by smoothness of $A,p_0$ and the multiplier norm of $\Pi$. Start a column at a unit vector of the projected fiber at $i$. Write $v(\sigma)$ for the evolved column. Its $\ell^2$ norm decays as $e^{-\lambda_0\sigma}$ by (1) and self-adjointness. On this residue class let $L_d$ multiply by $(j_d-i_d)/N$, $d=1,2$. It commutes with $\Pi$. Both $[L_d,\mathcal A_N]$ and $[L_d,[L_d,\mathcal A_N]]$ are bounded in $\ell^2$ by convolution with $|m|b_m$ and $|m|^2 b_m$. Applying Duhamel to $L_d v$ and then $L_d^2 v$ gives
$$
 \|L_d v\|_2\le C\sigma e^{-\lambda_0\sigma},\qquad
 \|L_d^2 v\|_2\le C(\sigma+\sigma^2)e^{-\lambda_0\sigma}.
$$
One may first compress to finitely many modes, where the gap and all commutator bounds persist. The bounded generators converge strongly on $\ell^2$ upon increasing the cutoffs, and Fatou passes the estimates to the limit. Cauchy–Schwarz with $\sum_{m\in\mathbb Z^2}(1+|m|^2)^{-2}<\infty$ now bounds the column sum by $C(1+\sigma^2)e^{-\lambda_0\sigma}$. Summing against the norm of the input columns proves (6). In particular $\mathcal A_N^{-1}$ is uniformly bounded by integration of (6).
