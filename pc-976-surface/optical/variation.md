# A limitation that survives a change of normal observer

[Main definition](proof.md) · [Uniform reduction](limits.md)

This test strengthens [the fixed time-normal calculation in #14761](https://github.com/DTitovAI/physics-commons-research/blob/afd1c4d52d70414338ac409e7101fa948fe80469/pc-976-flow/spin.md). It is an additional test of a scalar-flat exterior continuation law. That law is a stronger physical requirement than the four checks in the written question.

Take a round metric of radius $R$, $K=0$, $h=(1-\epsilon f)g_S/R$ with fixed smooth $f>0$. These are the data of the smooth nonnegative-scalar-curvature interiors in [the fill-in calculation, §5](https://github.com/DTitovAI/physics-commons-research/blob/afd1c4d52d70414338ac409e7101fa948fe80469/pc-976-flow/rigidity.md). Allow the entire comparison class of boosts $c+\eta$, where $c$ is arbitrary even as a function of $\epsilon$ and $\|\eta\|_\infty\le K_0\epsilon$. It includes the optical observer, for which $\eta=0$ and $c=\frac12\log\langle(1-\epsilon f)^2\rangle$.

**Proposition.** Write $A=\langle f\rangle$, $g=f-A$, $f_\ell$ for the degree-$\ell$ component, $\lambda_\ell=\ell(\ell+1)$, and $\|f_\ell\|^2=\langle f_\ell^2\rangle$. For either $Q=E$ or $Q=m$, uniformly in that boost class,
$$
 \frac{Q}{R}=\epsilon A-\epsilon^2\left(
 \frac{A^2}2+\sum_{\ell\ge1}\frac{\|f_\ell\|^2}{\lambda_\ell}\right)
 +O_{f,K_0}(\epsilon^3).                                             \tag{1}
$$
In particular even a change of constant rapidity growing without bound cannot repair the second-order discrepancy.

**Proof.** Use the notation of the [transfer lemma](limits.md). In the Cartesian trivialization suppress the inclusion of constants. Then
$$
 T=T_0+\epsilon f,\quad T_0=\boldsymbol\sigma\cdot(-i\omega_{\rm pos}\times\nabla),
 \quad T_0\Gamma=-2\Gamma\quad\text{on constants},\quad
 W=I-t\Gamma+\epsilon W_1,\quad \beta=\tfrac12\operatorname{tr}\langle W_1\rangle .
$$
The identity $T_0^2+T_0=-\Delta_\omega I$ follows from the angular momentum commutators. The multiplier $W_1$ is uniformly bounded and $\beta=O(|t|+\epsilon)$ by expansion of $e^{-\eta\Gamma}$. No differentiability in the small parameter is assumed.

In the polar basis $\Lambda=\epsilon A I+O(\epsilon^2)$. Write
$$
 V=I+\epsilon(D+S)+O_{H^1}(\epsilon^2),\qquad
 D=(\langle V\rangle-I)/\epsilon,\qquad
 S=-T_0^{-1}(g I)+\tfrac12 t A\Gamma .
$$
Here $T_0^{-1}$ acts on the complement of constants. Indeed projecting $TV=WV\Lambda$ onto it yields $T_0 S=-g I-tA\Gamma$ with a remainder $O(\epsilon)$ after division by $\epsilon$. This gives the stated expansion even if $D$ varies with $\epsilon$. Projecting onto constants gives
$$
 \Lambda=\epsilon A I+\epsilon^2\big[
 \langle(gI+tA\Gamma)S\rangle-A\langle W_1\rangle\big]+O(\epsilon^3).
$$
The terms involving $D$ cancel. By self-adjointness,
$\langle\Gamma S\rangle=\langle\Gamma g\rangle/2+t A I/2$.
On degree $\ell\ge1$ the inverse is $(T_0+I)/\lambda_\ell$, and the integrated expectation of a rotation derivative against the same real profile vanishes. Orthogonality of degrees gives, writing $L=\sum_{\ell\ge1}\|f_\ell\|^2/\lambda_\ell$,
$$
 \tfrac12\operatorname{tr}\Lambda
 =\epsilon A+\epsilon^2(-L+t^2 A^2/2-A\beta)+O(\epsilon^3).           \tag{2}
$$

The normalization $V^\dagger W V=I$ (including averaging) implies
$$
 D+D^\dagger=t\langle\Gamma S+S^\dagger\Gamma\rangle-
 \langle W_1\rangle+O(\epsilon).
$$
Hence $d_*=\langle|\det V|\rangle=1+\epsilon(t^2 A-\beta)+O(\epsilon^2)$. For this step use the pointwise bound
$\big||\det(I+H)|-1-\operatorname{Re}\operatorname{tr}H\big|\le C_1|H|^2$
by Taylor expansion near zero and a quadratic bound away from zero. Only an $L^2$ estimate is needed.

By (3) in the transfer lemma, $B/C\ge1+c_1t^2-c_2\epsilon^2$ with $c_1>0$. Also $1/d_*\le1+O(\epsilon |t|+\epsilon^2)$, so completing the square gives
$$
 a/C=1-\epsilon(t^2 A-\beta)+O(\epsilon^2)
$$
uniformly, even when the ceiling is active. Insert in $(a/C)\Lambda-(1-t^2)\Lambda^2/2$. The two $\beta$ terms cancel. The three $t^2 A^2$ coefficients are $1/2,-1,1/2$, also summing to zero. This proves (1) for energy. As $A>0$, $E/R=\epsilon A+O(\epsilon^2)$ and $|\mathbf P|/R=O(\epsilon^2)$ give $(E-m)/R=O(\epsilon^3)$. This proves (1) for mass.

**Comparison.** For these data [Bo Chen's round Shi-Tam formula](https://github.com/bochencs/pc0976-bartnik-spectral-flux-descent/blob/2fd68220c4fcc6f814b9ea3a2a70cc6ec5c3f1bc/PROOF.md) yields
$$
 \mathcal M/R=\epsilon A-\tfrac12\epsilon^2
 \left(A^2+\sum_{\ell\ge1}\frac{\|f_\ell\|^2}{1+\lambda_\ell}\right).
$$
Subtract (1). The coefficient of $\epsilon^2$ in $(\mathcal M-Q)/R$ is
$\sum_{\ell\ge1}(\lambda_\ell+2)\|f_\ell\|^2/[2\lambda_\ell(1+\lambda_\ell)]$.
It is strictly positive for every nonconstant profile. For $f=1+\cos\theta/2$ it is $1/36$ by the squared dipole norm $1/12$. The new conclusion is uniformity over the indicated observer class and both scalar readings. No result about arbitrary order-one angular oscillations is claimed.
