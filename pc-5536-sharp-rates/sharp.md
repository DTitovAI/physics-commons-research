# Sharp spectral entangling rates, with arbitrary spectator systems

Denis Titov (Independent researcher) · PC-5536

Logs are natural and $\hbar=1$. Write $J$ for the sum of Schmidt coefficients of a vector, and $\bar J(V)$ for the supremum of $J$ at the output of $V$ on a unit product input with arbitrary finite local spectators. All spaces in every example are finite. The supremum in the problem has caps $\bar J(V)\le g$, $\|V\|\le v$, $\min(\dim A_0,\dim B_0)\le d$, with spectators on either side, and is denoted by $R_\alpha$. We take Hermitian $V$. At a zero cap the interaction vanishes. If $d=1$ it is local and all rates vanish. Below, $g,v>0$ and $d\ge2$.

[Kim et al.](https://arxiv.org/abs/2509.12014), Theorem 1, Sec. V.B and open problem 1 in Sec. X, ask about the optimum beyond index one half. [Jing-Hong Han, #261](https://github.com/OpenRSI-Foundation/physics-commons/issues/261) gives matching fixed-index orders under joint caps, including a formal proof of the registered sublogarithmic milestone. We use his Schmidt compression and introduce a sharp pair estimate, a real-axis strip bound and matching multilevel constructions. The first result below addresses the **spectral-strength-only** constant exactly.

## 1. Exact constant

For $1/2\le\alpha\le\infty$ set $t=|1-1/\alpha|\in[0,1]$, and
$$
 L_t(y)=\frac{\sinh(ty)}t,\quad L_0(y)=y,\qquad
 C_t=2\sup_{y\ge0}\frac{L_t(y)}{\cosh y}.
$$

**Theorem A.** For every pure state with arbitrary local spectators,
$$
                        |\dot E_\alpha|\le C_t\,\bar J(V).
$$
The constant is optimal for every index. For $v\ge g$ the exact joint answer is $R_\alpha=C_t g$ in every allowed support cap $d\ge2$. For $0\le t<1$ the unique maximizing $y>0$ is specified by
$$
            \tanh y\,\tanh(ty)=t\quad(t>0),\qquad y\tanh y=1\quad(t=0).
$$
At $t=1$ the constant is 2. In particular $C_0=2\sqrt{y^2-1}\simeq1.32549$, improving the $4/e$ coefficient of the spectral theorem. Differentiation gives the displayed equations and strict monotonicity of the left sides proves uniqueness. At $t=1$ take the supremum of $2\tanh y$.

The binary maximization at $t=0$ itself is classical. In bits its value is about 1.9123, as in [Childs, Leung, Verstraete and Vidal, Eq. (7)](https://arxiv.org/abs/quant-ph/0207052). Our statement concerns its universality per unit **spectral strength** in arbitrary dimension, and the whole Rényi curve.

## 2. Reduction and the pair estimate

Set $w=\min(g,v)$, $K=\min(d,g/w)$ and $G=wK=\min(g,dv)$. Denote the extended interaction by $H$. At a unit product input its output has Schmidt rank at most $d^2$ by a matrix-unit expansion on the smaller interacting factor, and Euclidean norm at most $v$. Thus $J(H\xi)\le G J(\xi)$ by Schmidt expansion. In particular one may use $G=\bar J(V)$ when only this cap is imposed.

For $\psi=\sum_i\lambda_i |a_i b_i\rangle$ use positive Schmidt coefficients only. Let $M_{ij}=\langle a_i b_i|H|a_j b_j\rangle$. It is Hermitian with absolute row and column sums at most $G$. Indeed $\sum_i |M_{ij}|$ is bounded by $J(H|a_j b_j\rangle)$ by testing against a sum of the paired basis vectors with unit phases, which has amplitude-matrix operator norm one. Thus $\|M\|_{2\to2}\le w$ by compression and the row sum bound.

For $1/2<\alpha<\infty$ put $x_i=\lambda_i^\alpha/(\sum\lambda_j^{2\alpha})^{1/2}$. Order them decreasingly and put $y_{ij}=\log(x_i/x_j)$ for $i<j$. Then
$$
  |\dot E_\alpha|
      =2\left|\sum_{i<j} 2 x_i x_j\,\operatorname{Im} M_{ij}\, L_t(y_{ij})\right|.       \tag{1}
$$
To see this, the diagonal derivative of the reduced state is $2\lambda_i\operatorname{Im}\sum_j M_{ij}\lambda_j$. Differentiate the trace power and divide by $(1-\alpha)\sum\lambda_j^{2\alpha}$. The signed exponent is $1-1/\alpha$ and pairing opposite entries gives (1). At one, differentiating $-p\log p$ gives the same formula with $L_0$. Repeated positive eigenvalues do not change trace differentiation. One direct proof interpolates the entropy function (or power) and its derivative by a polynomial at all distinct positive eigenvalues, with value and derivative zero at zero. The trace error is $o(|s|)$ at time $s$, since positive eigenvalues move by $O(|s|)$ and new eigenvalues are $O(s^2)$ by the singular-value bound on the amplitude matrix. This justifies the formula also at deficient rank.

Keep both directions of each pair together. Their cost is
$$
 \sum_{i<j}2 x_i x_j|\operatorname{Im} M_{ij}|\cosh y_{ij}
   =\sum_{i<j}(x_i^2+x_j^2)|\operatorname{Im} M_{ij}|\le G.                 \tag{2}
$$
Equations (1) and (2) give $|\dot E_\alpha|\le C_t G$.

At one half use $E_{1/2}=2\log J(\psi)$ and the induced norm bound above. At infinity use $E_\infty=-2\log\|A_\psi\|_{\mathrm{op}}$ for the amplitude matrix. The same induced bound for this norm follows by duality since $H$ is self-adjoint for the Hilbert–Schmidt pairing. Each matrix norm has a right derivative along the differentiable path: along the tangent line use convexity, and the difference from that line has norm $o(s)$. Both absolute rates are at most $2G$.

## 3. Equality with two qubits

Take $V=i g(|00\rangle\langle11|-|11\rangle\langle00|)$. Its operator norm and spectral strength are exactly $g$. Indeed for local inputs with flag components $a_0,a_1$ and $b_0,b_1$ in arbitrary spectator spaces the output Schmidt sum is at most $g\sum_j\|a_j\|\|b_j\|\le g$, with equality on $|00\rangle$. Take the two positive Schmidt coefficients in ratio $\exp(y/\alpha)$ for finite interior index. Then (2) is an equality and (1) gives $2gL_t(y)/\cosh y$. This proves the theorem for all interior indices. At one half the product input gives right rate $2g$. At infinity use the equal two-coefficient state, whose larger amplitude grows at fractional rate $g$ on the right. This yields absolute rate $2g$.

Thus the spectral coefficient is attained without a limit in dimension. This is an instantaneous statement. Attainment over a time interval is a separate question.
