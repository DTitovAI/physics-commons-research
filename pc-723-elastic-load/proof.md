# Large loads in nondiffusive Stokes–Oldroyd flow and the terminal deformation

Denis Titov · Independent researcher · [PC-723](https://openrsi.foundation/openrsi-physics/#commons/p/PC-723)

## 1. Result

We use the unit torus with exactly the coefficients in the question. See [material coordinates](coordinates.md) for the equations, Wiener norm $\|\cdot\|$, projection $\Pi$, local existence and continuation. Throughout, $\operatorname{cof}D=(\operatorname{tr} D)I-D^T$ for a two-by-two matrix, including singular $D$.

Let $A$ be a smooth symmetric uniformly positive matrix field with $\operatorname{div}A=\nabla p_0$. For a positive integer $N$ use $A_N(a)=A(Na)$, $p_N(a)=p_0(Na)$. Fix a set of such dilations. Assume a uniform stiffness bound on divergence-free gradients $J$,
$$
 \int J:\mathcal T_N(J)\ge \lambda_0\int |J|^2,\qquad
 \mathcal T_N(J)=J A_N-p_N\operatorname{cof}J,\qquad \lambda_0>0 .      \tag{1}
$$
The integrals use real matrices. The symmetric form extends as a Hermitian form on complex fields. A constant change of pressure has no effect, since cofactor rows of gradients have zero divergence.

A concrete class valid at **every** dilation consists of $A=L+fI$ with symmetric divergence-free $L\ge l I$, $f\ge b$, $l,b\ge0$ and $l+b>0$. Indeed use $p_0=f$. On trace-free matrices the contribution from $f$ is $2f|\operatorname{sym}J|^2$ and $2\int|\operatorname{sym}J|^2=\int|J|^2$ for divergence-free gradients. Thus (1) holds with $\lambda_0=l+b$. Neither the oscillation of the scalar nor the condition number of a fixed background has to be small.

**Theorem 1.** For some $\epsilon,c,C>0$ depending on the undilated background and the common gap in (1), take
$$
 C_0=I+K(A_N+R),\qquad K>0,\quad R=R^T\text{ smooth},\quad \|R\|\le\epsilon .
$$
Then there is a unique global smooth solution, with $C$ strictly positive definite. Put $g=\|\Pi R\|$ and start the particle map at the identity. Uniformly in $K,N$ and in the frequencies of $R$,
$$
 \|\nabla_a U(t)\|\le C K g\,e^{-t-cK(1-e^{-t})},\qquad
 \int_0^\infty \|\nabla_a U(t)\|\,dt\le Cg\min(1,K).                \tag{2}
$$
Here $U=u\circ X$. In particular the initial velocity gradient can have arbitrarily large norm $K g$, and the terminal displacement gradient $D_\infty=\lim_{t\to\infty}(\nabla_a X(t)-I)$ exists in the Wiener algebra.

For a small real parameter $s\ge0$ define $D_*(s)$ as the unique small mean-zero displacement gradient of a volume-preserving map that puts $A_N+R+sI$ in pressure balance. Precisely, for $F=I+D_*(s)$ the tensor with value $F(A_N+R+sI)F^T$ at the image point has divergence equal to a gradient. This condition is understood through the material weak Stokes equation in Section 4. For $K$ sufficiently large,
$$
 \|D_\infty-D_*(0)\|\le C g/K,\qquad
 \|D_\infty-D_*(1/K)\|\le C g/K^2.                              \tag{3}
$$
Both powers are sharp. The second predictor uses the static balance of the **full initial tensor**, since multiplying a tensor by $K$ preserves pressure balance.

**Converse and instability.** [Theorems 2 and 3](instability.md) prove that (1) is equivalent to a uniform time-one response bound of the form $\|D(1)\|\le Cg$. A smooth positive annular equilibrium can violate (1) strictly. At such a profile an exponentially small perturbation produces a deformation bounded away from zero at time one as $K$ grows. The solution in this example is smooth through the observation time.

This proves global regularity on a restricted large-data class. The unrestricted question remains open. The small relative perturbation is imposed on the initial tensor. There is no bound on its derivatives and no assumed estimate on the future solution.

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

## 3. Differentiating away the large balanced field

Use $k(t)=K e^{-t}$ and write
$$
 C\circ X=I+\Sigma+k F(A_N+R)F^T,\qquad
 \Sigma_t=G+G^T+G\Sigma+\Sigma G^T-\Sigma,\quad \Sigma(0)=0.      \tag{7}
$$
By (A2) subtract the pressure $k p_N$ and the divergence-free tensor $k(A_N-p_N I)$ in labels. The identity $\operatorname{cof}(I+D)=I+\operatorname{cof}D$ gives the exact equations
$$
 S=\Sigma B^T+k[\mathcal T_N(D)+F R],\qquad H=-\mathcal P_D S.       \tag{8}
$$
In particular $H(0)=-K\Pi R$. The potentially large term $k A_N$ itself is absent in $S$.

Since $(B^T)_t=-G^T B^T$, the derivative of the flux is
$$
 S_t=-S+(G+G^T+G\Sigma)B^T+k[\mathcal T_N(H)+HR].
$$
The identity $\mathcal P_D[(G+G^T)B^T]=H$ follows from (4) with zero pressure, since the Eulerian divergence of $(\nabla u)^T$ is zero. Differentiation of (8) now gives
$$
 H_t=-2H-k\mathcal P_D\mathcal T_N(H)
     -\mathcal P_D[G\Sigma B^T+kHR]-\mathcal P'_D[H]S.            \tag{9}
$$
In particular the two unit damping terms have the same sign.

Set $h=\|H\|$, $d=\|D\|$, $z=\Pi H$, and $\rho=\|R\|$. For $d$ small we have $h\le2\|z\|$ by the trace estimate in the appendix. Project (9), use $\|H-z\|\le Cdh$, (5) and $\|S\|\le C(\|\Sigma\|+k(d+\rho))$. This gives
$$
 z_t+2z+k\mathcal A_N z=e,\qquad
 \|e\|\le C\big(\|\Sigma\|+k(d+\rho)\big)\|z\|.                \tag{10}
$$
Every constant here is independent of $N,K$.

Bootstrap on $\int_0^t h\le\delta$ for a small fixed $\delta$. Then $d\le\delta$, $\|G\|\le C h$, and (7) implies $\sup\|\Sigma\|\le C\delta$ by Gronwall. Let $\xi(t)=K(1-e^{-t})$. Duhamel and (6) applied to (10), with weight $\exp(2t+\lambda_0\xi(t)/2)$, give
$$
 \|z(t)\|\le C K g\exp[-2t-\lambda_0\xi(t)/2+
                          C\delta t+C(\delta+\rho)\xi(t)] .
$$
First take $\delta$ small, then $\epsilon$ small. This proves the first inequality in (2), for example with $c=\lambda_0/4$. Integration uses
$$
 \int_t^\infty K e^{-s-cK(1-e^{-s})}\,ds
   =\frac{e^{-c\xi(t)}-e^{-cK}}{c}.
$$
This proves the second inequality, and improves the bootstrap to $\delta/2$ if $\epsilon$ is sufficiently small. The same choice ensures $A_N+R>0$. For each finite $K$, (7) bounds $C$ in supremum norm and (2) controls the time integral of the velocity Lipschitz norm. Thus (A3)–(A4) give positivity and global smoothness. The gradient converges with
$$
 \|D_\infty-D(t)\|\le C g\,e^{-c\xi(t)}.                         \tag{11}
$$

## 4. Predicting the terminal configuration without solving the evolution

On mean-zero row gradients set
$$
 \mathcal F(D;R,s)=\left(
 \Pi\mathcal P_D[\mathcal T_N(D)+F(R+s I)],\
 \operatorname{tr}D+\det D \right).                              \tag{12}
$$
The scalar component has mean zero since the determinant of a periodic displacement gradient is a null Lagrangian, by integration by parts and approximation. Its vanishing is the volume constraint. A small gradient determines a map up to translation, and integrating the mean-zero displacement convention fixes it. The resulting map is a $C^1$ diffeomorphism by smallness. With the constraint imposed, the first component vanishes exactly at pressure balance. In fact the response in (4) has norm at most twice its projection for small $D$. Zero response means the flux is balanced by the pressure in (4), after reinstating $p_N$. This weak divergence-form definition uses no derivatives of the Wiener coefficients.

At $(D,R,s)=(0,0,0)$ the map vanishes. Its derivative in $D$ sends $J$ to $(\Pi\mathcal T_N J,\operatorname{tr}J)$. This is uniformly invertible. First recover the longitudinal part from the trace, then solve for the transverse part by (6). The local derivatives through second order in (12) are uniformly bounded by (5) and the algebra estimates. The implicit function theorem therefore gives a unique small zero $D_*(s)$ for small $\rho,|s|$, with uniform radii. In detail, in a small ball the derivative differs from the displayed invertible map by less than half its inverse norm reciprocal. Multiplying by that inverse gives a contraction for the equation and also
$$
 \|D-D_*(s)\|\le C\|\mathcal F(D;R,s)\| .
$$
At the origin the residual is $(\Pi R,0)$, so $\|D_*(s)\|\le Cg$. Moreover the variation with $s$ at a fixed $D$ is bounded by $C|s|\|D\|$ relative to $s=0$, by $\mathcal P_D B^T=0$ and $\|F-B^T\|\le C\|D\|$. Hence $\|D_*(s)-D_*(0)\|\le Cg|s|$.

We prove the more precise second bound of (3). Put $F_1=F(1)$ and $B_1=B(1)$. Apply (A3) to (7) with the initial identity term only. This gives
$$
 \Sigma(1)=e^{-1}(F_1 F_1^T-I)+
 \int_0^1 e^{s-1}\left[(F_1 B(s))(F_1 B(s))^T-I\right]ds .
$$
The norm of the last term is at most
$$
 C\int_0^1\int_s^1 h(v)\,dv\,ds
 =C\int_0^1 v h(v)\,dv\le Cg/K
$$
by (2) and $1-e^{-v}\ge(1-e^{-1})v$ on this interval. Multiplying by $B_1^T$ makes the first term $e^{-1}(F_1-B_1^T)$. The $B_1^T$ part is annihilated by (4). Divide (8) at time one by $k(1)$ to obtain
$$
 \|\mathcal F(D(1);R,1/K)\|\le C\big(h(1)/K+g/K^2\big)\le Cg/K^2 .
$$
Now use the local inverse bound and (11) to prove (3).

## 5. Sharp shear control and a two-dimensional class

Take $A=aI$, $a>0$, and let the only nonzero entries of $R$ be $R_{12}=R_{21}=b(y)$, a small smooth nonzero mean-zero function. The velocity is $(v(y,t),0)$, the transverse conformation is $C_{22}=1+a k(t)$, and the mean shear stress stays zero. Thus $v_y=-C_{12}$ and $(C_{12})_t=-(2+a k)C_{12}$. The remaining normal component solves a scalar linear equation. In labels only the $(1,2)$ entry of $D$ can be nonzero, and integrating gives
$$
 D_{\infty,12}=-K b\int_0^1 (1-z)e^{-aKz}\,dz
   =-\frac b a\left(1-\frac{1-e^{-aK}}{aK}\right).
$$
The static answer has $D_{*,12}(s)=-b/(a+s)$, since this cancels the transformed off-diagonal stress and the transverse normal stress is constant. Consequently
$$
 K(D_{\infty,12}-D_{*,12}(0))\longrightarrow b/a^2,\qquad
 K^2(D_{\infty,12}-D_{*,12}(1/K))\longrightarrow b/a^3.
$$
This proves sharpness for these predictors. It does not rule out still more accurate predictors using additional terms.

For a genuinely two-dimensional instance choose
$$
 A=\operatorname{diag}(2+\cos(2\pi a_2),\,2+\sin(2\pi a_1))
       +(2+\cos(2\pi(a_1+a_2)))I .
$$
Here $l=b=1$ in the background criterion. Set $R_{12}=R_{21}=\eta(\cos(2\pi M a_1)+\sin(2\pi L a_2))$ with other entries zero. For small fixed $\eta>0$, all positive integers $N,M,L$ and every $K>0$ are allowed. Both shear directions are active and $\|\Pi R\|=2\eta$. No alignment or restriction to functions of one coordinate is used by the theorem.
