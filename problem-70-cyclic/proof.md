# Splitting cyclic states of two qutrits and a sharp obstruction

Denis Titov · Independent researcher · 29 December 2026 UTC · AI-assisted draft

We use the unnormalized cone of finite sums of positive product matrices. Write $\Gamma$ for transpose on the second side, and $M$ for the comparison matrix preserving the diagonal and replacing each off-diagonal entry by minus its modulus. A positive operator is APPT if every global unitary conjugate has positive semidefinite partial transpose. Put
$$
 V_s=\operatorname{span}\{|i,i+s\rangle:i\in\mathbb Z/3\},\qquad s\in\mathbb Z/3 .
$$
A cyclic operator preserves these three spaces in some product basis. Each cell $(i,j)$ has row $i$. All statements about fixed rows concern the chosen first local basis.

**Theorem 1.** Let $R$ be cyclic with $aI\preceq R\preceq bI$, $0<a\le b\le7a/3$. If $M(R^\Gamma)\succeq0$ then $R$ is separable. There is a decomposition into three PPT positive operators on the three coordinate pairs of rows. In particular this works for APPT inputs with this structure. All nine diagonal entries may differ. The phases are unrestricted.

This theorem only requires the displayed comparison test in one orientation. For example the diagonal matrix with three entries $7/3$ and six entries 1 meets the hypotheses and fails APPT. Pair the three large entries with the negative eigenvalues of the partial transpose of a maximally entangled pure projector. The expectation is $(6-7)/3<0$. Theorem 2 identifies an exact limit to extending the decomposition.

## 1. Triangles and budgets

A coherence joining $(i,i+s)$ and $(k,k+s)$ moves to the pair $(i,k+s),(k,i+s)$ under $\Gamma$. The new pairs form three disjoint triangles of constant sum of indices. Each triangle contains each row and each original block once. The opposite cell is $(h,h+s)$ where $h=-i-k$. Thus the opposite edge at a cell came from the other two cells of its original block. For any one triangle its three edges originated in three different blocks. A global diagonal unitary can independently make those three original entries nonpositive real, so APPT implies positivity of the comparison block. Use a separate unitary for each triangle.

Rescale to $a=1$. At cell $i$ split the diagonal $a_i$ into two nonnegative shares, one for each pair containing its row. Assign each original edge entirely to its row pair. For any pair, both before and after $\Gamma$, the assigned edges form a matching on the six cells. It suffices that the two endpoint shares cover the squared edge modulus by their product in both matchings. Then the corresponding operator on two rows is positive and PPT, hence separable by [Horodecki, Horodecki and Horodecki](https://arxiv.org/abs/quant-ph/9605038). Adding the three embedded operators proves the claim.

## 2. Reserves for the original edges

Put $q=2/3$, $t=2q$, $r_i=a_i-1\in[0,t]$, $k=2/9$ and $g_i=1/6+3r_i/4=3(r_i+k)/4$. We have $2g_i\le a_i$. For an original edge $z_{ij}$, positivity of $R-I$ and $(1+t)I-R$ gives
$$
 |z_{ij}|^2\le\min\{r_i r_j,(t-r_i)(t-r_j)\}\le g_i g_j .
$$
Indeed if $r_i+r_j\le t$, then $\sqrt{g_i g_j}\ge1/6+(3/4)\sqrt{r_i r_j}\ge\sqrt{r_i r_j}$. Otherwise apply this to the smaller coordinates $t-r_j,t-r_i$. Define
$$
 f_i=\max_{j\ne i\text{ in the same block}} |z_{ij}|\sqrt{g_i/g_j},\qquad m_i=a_i-f_i.
$$
Thus $0\le f_i\le g_i\le a_i/2$ and $f_i f_j\ge|z_{ij}|^2$. Keeping both shares in $[f_i,m_i]$ suffices for the original edges.

For $x$ the modulus of the opposite edge in the transposed triangle, we claim
$$
 m_i>8/9,\qquad
 m_i\ge q^2+qx\sqrt{(a_i-q^2)/(1-x^2)}. \tag{1}
$$
The operator bound $\|R-(1+q)I\|_{\rm op}\le q$ bounds every edge by $q$. Each original edge at $i$ shares its other endpoint $j$ with the original edge of modulus $x$. The squared column norm gives $|z_{ij}|^2\le U=q^2-x^2$. If $r=r_i>0$ then $r_j\ge |z_{ij}|^2/r$. Monotonicity in the squared modulus yields
$$
 f_i^2\le F(r,U)=\frac{r(r+k)U}{kr+U}.
$$
Take $F=0$ at $r=0$. Since $F\le r(r+k)<(r+1/9)^2$, the first part follows. For the second it suffices that
$$
 \sqrt F+\sqrt{q^2x^2(r+5/9)/(1-x^2)}\le r+5/9 .
$$
At $x=0$ use the first bound. Otherwise put $u=9r$, $w=4/(9x^2)-1$, both nonnegative, and set
$$
 H=u(1+w)+18w,\quad J=5+9w,\quad D=HJ,\quad
 A=18u(u+2)wJ,\quad B=16(u+5)H.
$$
For $H=0$ directly substitute $r=U=0$. Otherwise multiplying by $9\sqrt D$ gives $\sqrt A+\sqrt B\le(u+5)\sqrt D$. Both $C=(u+5)^2D-A-B$ and $C^2-4AB$ have only nonnegative coefficients. The [integer expansion](identity.py) computes each by convolution and verifies every coefficient. See its [output](identity.out) in ascending powers of $u$ down rows and $w$ across columns. Squaring twice proves (1).

## 3. One cap at a time

First suppose all three transposed edge moduli $z,x,y$ at $ij,jl,li$ are positive. Temporarily impose only the transposed product constraints, nonnegativity and the diagonal sums. For either directed edge from any vertex $i$ we can choose a feasible allocation with that **one** share at most $m_i$.

Indeed normalize the comparison diagonal to one and set $Z=z/\sqrt{a_i a_j}$, $X=x/\sqrt{a_j a_l}$, $Y=y/\sqrt{a_l a_i}$. The determinant condition gives $0<Y\le Y_*=\sqrt{(1-Z^2)(1-X^2)}-ZX$. Increase the last normalized modulus to $Y_*$. The resulting comparison matrix has positive null vector
$$
 v=\left(1,\frac{Z+X Y_*}{1-X^2},\frac{Y_*+XZ}{1-X^2}\right).
$$
For each normalized edge of modulus $W_{uv}$ assign the share $a_u W_{uv}v_v/v_u$ from $u$ to $v$. The null equation gives exactly the diagonal sums. The products cover the original demands. With $h=z^2/a_j$ the share from $i$ to $j$ is
$$
 a_i Z\frac{Z+X Y_*}{1-X^2}
 =h+\frac{X}{\sqrt{1-X^2}}\sqrt{h(a_i-h)}
 \le q^2+qx\sqrt{\frac{a_i-q^2}{1-x^2}}\le m_i.
$$
Here $X\le x$, $h\le q^2\le a_i/2$, and the last step uses (1).

## 4. All six caps at once

Number each triangle cyclically. Let $s_i$ go to $i+1$ and $a_i-s_i$ to $i-1$. If $w_i$ is the transposed modulus on $i,i+1$, then
$$
 s_{i+1}\le T_i(s_i),\qquad T_i(s)=a_{i+1}-w_i^2/s .
$$
Without the caps the feasible set in the diagonal box is nonempty by Section 3, compact by the original product constraints and convex by concavity of $T_i$. Its coordinates are strictly interior to the diagonal intervals since every edge is positive. The projection on coordinate $i$ is a closed interval $[\ell_i,u_i]$. Section 3 on the two directions gives $\ell_i\le m_i$ and $u_i\ge f_i$. Also $T_i(u_i)\ge u_{i+1}$ by monotonicity.

By (1),
$$
 T_i(m_i)>a_{i+1}-1/2\ge\max(f_{i+1},1/2),\qquad
 T_{i+1}(T_i(m_i))>a_{i+2}-8/9>f_{i+2}.
$$
A feasible allocation exists with coordinate $\min(u_i,m_i)$ by the projection statement. Following its three inequalities starting at $m_i$ gives $T_{i+2}(T_{i+1}(T_i(m_i)))\ge\min(u_i,m_i)$. Now set
$$
 s_i=\min\{u_i,m_i,T_{i-1}(m_{i-1}),T_{i-1}(T_{i-2}(m_{i-2}))\}.
$$
Each entry is positive and at least $f_i$. Applying $T_i$ to the first gives at least $u_{i+1}$, the next two yield terms in the next minimum, and the last gives at least $\min(u_{i+1},m_{i+1})$. This proves all inequalities simultaneously.

If there is a zero edge, call its endpoints leaves and the third cell the center. Use $m_i$ from each leaf to the center and $f_i$ to its fellow leaf. Split the center equally. Each product toward the center is at least $m_i/2>q^2$. Applying these constructions separately in the three triangles and retaining the original-edge reserves proves Theorem 1.

**Perturbations.** Restore the original scale. For $\mu=\lambda_{\min}(M(R^\Gamma))$, any Hermitian perturbation of Frobenius norm at most $\min(\mu,(7a-3b)/4)$ preserves separability. Subtract that radius times the identity, apply Theorem 1 and add back the perturbed identity using the [Gurvits–Barnum ball](https://arxiv.org/abs/quant-ph/0204159). If the radius equals $a$ the statement follows directly from the ball.

## 5. A sharp obstruction even in one cyclic block

**Theorem 2.** Let $v=\sum_i c_i|ii\rangle$ be unit, $Q=P_{V_0}-vv^*$ and $R_t=I-tQ$, $0\le t\le1$. Every $R_t$ is separable. Uniformly over $v$, the largest $t$ for which the coordinate two-row PPT construction is possible is $3/4$. This also holds for arbitrary two-row positive summands if the PPT requirement on the summands is dropped. The spectrum is APPT exactly for $t\le2(\sqrt2-1)$.

To see separability, take independent uniform fourth roots $u_i$ and average the projector of the product with factors $(\sqrt{|c_i|}\,u_i)_i$ and $(\sqrt{|c_i|}\,\mathrm{phase}(c_i)\bar u_i)_i$, taking any unit phase at zero. The surviving terms are $vv^*$ and the diagonal entries $|c_i c_j|$ on $|ij\rangle$, $i\ne j$. Multiply by $t$ and add the remaining nonnegative diagonal, including $1-t$ on $V_0$.

Any sum of positive two-row matrices compresses to a sum of positive matrices on pairs of coordinates in $V_0$. Their comparison matrices are positive there. By the triangle inequality, testing on nonnegative vectors shows that the comparison matrix of the sum is positive too, since taking absolute values of the test vector can only decrease its comparison quadratic form. For $|c_i|^2=1/3$ its eigenvalue on the constant vector is $1-4t/3$. Thus the construction is impossible above $3/4$, even with unrestricted sharing of the row-diagonal blocks.

Conversely put $r_i=|c_i|^2$ and $D_i=1-t+2tr_i$. The comparison matrix on $V_0$ is $\operatorname{diag}(D_i)-t|c||c|^T$, where $|c|$ is the vector of moduli. For $t\le3/4$ concavity gives
$$
 \sum_i t r_i/D_i\le t/(1-t+2t/3)\le1.
$$
In particular the positive vector $w_i=|c_i|/D_i$ on nonzero coordinates, extended by ones on zero coordinates, satisfies $Mw\ge0$ for this comparison matrix. Assign $t|c_i c_j|w_j/w_i$ of cell $ii$ to the pair $ij$. The sums fit, and the products equal the squared coherences. For the transposed pairs allocate $t|c_i c_j|$ on both $ij,ji$, which are unused and have budget one. Each summand is positive and PPT. Add the diagonal remainder to any allowed pairs.

Finally, the two largest eigenvalues of the partial transpose of a pure projector sum to $s_1^2+s_1s_2$ for ordered Schmidt amplitudes. Its maximum equals $(1+\sqrt2)/2$, by the largest eigenvalue of the matrix with first row $(1,1/2)$ and second row $(1/2,0)$. Aligning $Q$ with that two-plane shows that the minimum over the global-unitary and pure-vector tests for PPT is $1-t(1+\sqrt2)/2$. This proves the stated endpoint. [Qian's theorem](https://github.com/OpenRSI-Foundation/physics-commons/issues/10993) already handles absolute separability for the two-deficit APPT spectra. The contribution here is the exact obstruction to a concrete decomposition.

The [companion obstruction](opposite.md) concerns two raised eigenvalues and allows arbitrary matrix-valued allocations. Both examples are separable. Neither gives an entangled APPT state.
