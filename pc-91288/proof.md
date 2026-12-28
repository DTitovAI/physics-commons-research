# A sharp Gaussian width-information bound for any finite number of modes

## Statement and scope

Use the [PC-91288 convention](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91288), permuting rows and columns to put each $(q_i,p_i)$ together. Write $J=\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)$ and $\Omega_n=\bigoplus_1^n J$. Let $V=\bigoplus \nu_i I_2$, $D=\bigoplus\mu_i I_2$, with $\nu_i\ge1$ finite and real responses, and let $M$ be any real symmetric matrix with $M+i\Omega_n\succeq0$. Define
$$
 F=\tfrac12\operatorname{tr}(((V+M)^{-1}D)^2),\qquad
 F_{\rm sep}=\sum_i\frac{\mu_i^2}{\min(2\nu_i^2,(\nu_i+1)^2)}.
$$

**Theorem.** For every finite $n$,
$$
 F\le c F_{\rm sep},\qquad c=4-2\sqrt2 .
$$
For a nonzero response the inequality is strict for each finite $M$. The supremum of the ratio over the data and measurements is $c$ for each $n\ge2$. This includes the four-mode question with arbitrary squeezing, correlations and signed responses. Only covariance derivatives of the specified scalar-block form are considered.

The constant and the two-mode limiting construction are due to prior work. The upper bound below uses a determinant identity for compressed tests. It bypasses the relaxation discussed after (S33) in [Liu, Wang and Ma](https://arxiv.org/pdf/2610.02625#page=20). We need no assertion on matrices outside the actual isotropic representation.

## 1. Scalar weights

For $0<u\le1$ set
$$
 w(u)=\min\{2,(1+u)^2\},\qquad
 k(u)=\max\{0,w(u)/c-1\},\qquad t(u)=k(u)/u .
$$
Write $r=\sqrt2-1$. Then $0\le k\le K=2/c-1=1/\sqrt2<1$. For all $0<u,v\le1$,
$$
 t(u)v+t(v)u\le 2. \tag{1}
$$
Indeed on $(0,r]$ the positive branch of $t$ is $(u+2+(1-c)/u)/c$, which is increasing, and so is its positive part in the weak sense. Raising either argument below $r$ to $r$ therefore cannot decrease the left side. On $[r,1]^2$ the expression is $K(v/u+u/v)$, at most $K(r+1/r)=2$. At $(1,1)$ the value is $2K<2$.

## 2. A weighted trace inequality

Let $W=W^T$ be real with two-by-two blocks on any finite list of $u_i\in(0,1]$, and assume
$$
 W\big(\bigoplus_i u_i J\big)W=0 .
$$
Subscripts on $w,k,t$ mean evaluation at $u_i$. We prove
$$
 \sum_i w_i(\operatorname{tr} W_{ii})^2\le 2c\|W\|_F^2 . \tag{2}
$$

The $ii$ block of the zero product, using $BJB^T=(\det B)J$, gives
$$
 \sum_j u_j\det W_{ij}=0 .\tag{3}
$$
For a real symmetric two-by-two $A$ with eigenvalues $a,b$,
$$
 2\|A\|_F^2+4k_i\det A-(1+k_i)(\operatorname{tr} A)^2
 =(1-k_i)(a-b)^2\ge0 .
$$
Thus the left side of (2) divided by $c$ is at most
$$
 2\sum_i\|W_{ii}\|_F^2+4\sum_i k_i\det W_{ii}.
$$
Use (3) multiplied by $t_i$ and pair $ij$ with $ji$. The second term is
$$
 -4\sum_{i<j}(t_i u_j+t_j u_i)\det W_{ij}
 \le 4\sum_{i<j}\|W_{ij}\|_F^2 ,
$$
by (1), nonnegativity of the weights and $2|\det B|\le\|B\|_F^2$ from the two singular values. This proves (2), counting both copies of each off-diagonal block. No positivity of the test $W$ is required.

## 3. Dilation and duality

Factor $M+i\Omega_n=(A+iB)(A+iB)^*$ with real $A,B$ having $m$ columns each (one may take $m=2n$). Interleave their columns to form $L=[A_1,B_1,\ldots,A_m,B_m]$. Comparing real and imaginary parts gives
$$
 LL^T=M,\qquad L\Omega_m L^T=AB^T-BA^T=-\Omega_n .
$$
In particular $L$ has full row rank. Append $m$ auxiliary modes with $\nu=1,\mu=0$ and define on the enlarged list
$$
 u_i=1/\nu_i,\quad x_i=\mu_i/\nu_i,\quad
 U=\bigoplus_i u_iJ,\quad X=\bigoplus_i x_i I_2 .
$$
The real matrix $Q=(V+M)^{-1/2}[V^{1/2},L]$ satisfies
$$
 QQ^T=I,\quad QUQ^T=0,\quad
 QXQ^T=(V+M)^{-1/2}D(V+M)^{-1/2}=:Y.
$$
Here $V^{1/2}(\bigoplus_{i\le n}u_iJ)V^{1/2}=\Omega_n$. Consequently $2F=\|Y\|_F^2$ and $F_{\rm sep}=\sum_i x_i^2/w_i$.

For any real symmetric $H$ of the output size let $W=Q^THQ$. Then $WUW=0$ and $\|W\|_F=\|H\|_F$. By weighted Cauchy–Schwarz and (2),
$$
 (\operatorname{tr} HY)^2
 =\Big(\sum_i x_i\operatorname{tr} W_{ii}\Big)^2
 \le F_{\rm sep}\sum_i w_i(\operatorname{tr} W_{ii})^2
 \le 2cF_{\rm sep}\|H\|_F^2 .
$$
Taking $H=Y$ proves the theorem's upper bound. The same argument applies to any rectangular row isometry with $QUQ^T=0$ for the corresponding compressed Fisher objective.

For nonzero $D$, $Y\ne0$. Equality would force $\operatorname{tr} W_{ii}=0$ at each auxiliary mode by the equality condition for Cauchy–Schwarz. Each diagonal block must be scalar since $k_i<1$, so the auxiliary diagonal blocks vanish. Each block between different auxiliary modes vanishes too, by strict slack in (1) at $(1,1)$ in the off-diagonal estimate. Hence the full auxiliary block of $W$ vanishes. It is $L^T(V+M)^{-1/2}H(V+M)^{-1/2}L$, which forces $H=0$ by full row rank of $L$. This contradicts $H=Y\ne0$.

## 4. Sharpness

Use the [two-mode example in the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/11503). Put $b=1+\sqrt2$, $(\nu_1,\nu_2)=(1,b)$ and $(\mu_1,\mu_2)=(1,b^2)$. Rotate the modes to difference and sum, normalized by $\sqrt2$, on both quadratures. In the order $(q_-,p_-,q_+,p_+)$ choose the seed $\operatorname{diag}(s,s^{-1},s^{-1},s)$ for $s>0$. Each pair satisfies the uncertainty constraint, and the rotation is symplectic orthogonal.

As $s\downarrow0$ the two noisy coordinates have inverse covariance tending to zero. More explicitly, group $(q_-,p_+)$ first. The other block of $V+M$ has inverse $O(s)$ and the coupling stays bounded, so the Schur complement on the first two coordinates tends to $(1+b)I_2/2$ and the off-diagonal inverse blocks vanish. The response on the first two coordinates is $(1+b^2)I_2/2$. Thus
$$
 F\longrightarrow ((1+b^2)/(1+b))^2=4,\qquad
 F_{\rm sep}=(1+b^2)/2=2+\sqrt2.
$$
The ratio tends to $c$. Extra silent independent modes with vacuum seed do not change it. Even if one requires widths strictly above one for a two-sided physical derivative, the same supremum follows by continuity, first perturbing the first width at each fixed finite squeezing. This completes the proof.
