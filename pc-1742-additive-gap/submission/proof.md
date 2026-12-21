# A bounded additive gap at the isotropic steering threshold

Denis Titov · Independent researcher · Physics Commons PC-1742

## Result

Let $v_d$ be the critical visibility for all finite POVMs on the $d$-dimensional isotropic state. Write $b_d=(H_d-1)/(d-1)$ for the projective threshold. For $d\ge3$ I obtain
$$
                 \boxed{\log d-25\ \le\ d v_d\ \le\ d b_d.}                 \tag{1}
$$
Logarithms are natural. In particular $d v_d=\log d+O(1)$ and $b_d-v_d=O(1/d)$. The proof gives no positive lower bound from (1) alone for $d\le e^{25}$. It leaves exact equality open. The upper bound is the projective bound in the problem. The previous lower estimate in [#2346](https://github.com/OpenRSI-Foundation/physics-commons/issues/2346) had a loss $2\log\log d+\log\log\log d+O(1)$ in $d v_d$.

The idea is to use thresholds spaced one unit apart, descending only on a shortage of outcomes. Correct the scalar probabilities first. The remaining matrix errors can then be measured by conditional **standard deviations**, even though the corresponding means grow like the threshold. Repair these errors where two outcomes are simultaneously available. Near-parallel pairs can be omitted entirely.

## 1. Variables and target

It suffices to consider $L=\log d-25>0$. Put $\mu=d e^{-L}=e^{25}>2^{36}$ (one can use $e>2.718$). Refine an arbitrary finite POVM spectrally to $w_i P_i$, where $P_i=e_i e_i^*$ for unit $e_i$, $w_i>0$, $\sum w_i P_i=I$. Use $p_i=w_i/d$. Take a complex circular Gaussian $Z$ of covariance $I$, $W=ZZ^*$, $X_i=|e_i^*Z|^2$. Its independent coordinate powers in every orthonormal basis are unit exponentials. The common parent is $W\,d\Pr$. We seek responses $p_i R_i$ with
$$
 R_i\ge0,\qquad \sum p_iR_i=1,\qquad
 \mathbb E R_i W=M_i=I+L(P_i-I/d).                                        \tag{2}
$$
These give visibility $L/d$. Coarsen the labels afterwards. Transposition and division by $d$ give the corresponding isotropic assemblage. No restriction is placed on the number of labels.

For $t\ge0$ define $q_{it}=e^t{\bf1}_{X_i\ge t}$, $N_t=\sum_j w_j{\bf1}_{X_j\ge t}$, $\mu_t=d e^{-t}$ and $S_t=N_t/\mu_t=\sum_i p_iq_{it}$. Omit $t$ at $L$. With $Q=Z^*YZ$ for a Hermitian test $Y$, put
$$
 m_{it}=\operatorname{tr}Y+t\, e_i^*Ye_i,\qquad
 D_{it}^2=\operatorname{tr}Y^2+2t\|(I-P_i)Ye_i\|^2.
$$
These are exactly the mean and variance of $Q$ under the probability density $q_{it}$. Indeed the first energy becomes $t+$ a unit exponential, its phase stays uniform and the orthogonal complement stays independent. Expansion by blocks gives the formula. In particular $\mathbb E q_i W=I+L P_i$. We write $D_i=D_{iL}$ and $m_i=m_{iL}$.

## 2. Conditional counts

Condition on the projection $z$ of $Z$ onto a fixed subspace of dimension $r=1$ or $2$. Write $c_j$ for the squared projection of $e_j$ there. Thus $\sum w_j c_j=r$. Replace the weights of $N_t$ by $a_j=w_j(1-c_j)$ to form $J_t$. Then $0\le N_t-J_t\le r$. The normalized complementary vectors with weights $a_j$ resolve the identity on the complement. Let $m$ be the conditional mean of $J_t$. We use
$$
 \operatorname{Var}(J_t\mid z)\le m,\qquad
 \mathbb E[e^{-sJ_t}\mid z]\le \exp(m(e^{-s}-1)),\quad s\ge0.                \tag{3}
$$
Indeed the geometric Gaussian product inequality with weights $a_j$ bounds the moment generating function by $\prod_j(1+b_j(e^u-1))^{a_j}$ for any real $u$, where $b_j$ is the conditional hit probability of ray $j$. Taking logs and using $\log(1+x)\le x$ gives the second bound and comparing expansions at zero gives the first. Zero complementary vectors carry zero weight.

For completeness, realify the normalized complementary projections to coisometries $U_j$ with $\sum_j a_j U_j^*U_j=I$. Rescale to standard real Gaussians. For the positive bounded factors $F_j$ (exponentials of indicators) set $h_j=\log P_s F_j$, using the Ornstein–Uhlenbeck semigroup, and $H=\sum a_j h_j(U_j x)$. Differentiating $\mathbb E e^H$ and integrating the generator by parts gives the expectation of
$$
 e^H\left(\sum a_j|\nabla h_j|^2-\left|\sum a_j U_j^*\nabla h_j\right|^2\right)\ge0 .
$$
The inequality follows from the coisometry of the row with blocks $\sqrt{a_j}U_j^*$. Here the log evolution adds $|\nabla h_j|^2$ to the generator. Start at positive time for smoothness. The Gaussian convolution formula, bounded factors bounded away from zero, and null threshold boundaries justify both endpoints by dominated convergence. The limit at infinity is the product of the single expectations raised to their weights. This is the product argument used in #2346.

The following bounds hold uniformly in the fixed coordinates:
$$
 \mu_t-2r\le m\le\mu_t+12 r\|z\|^2/(t+1).                                  \tag{4}
$$
In fact $b_j=\Pr(|h+\sqrt{1-c_j}\,g|^2\ge t)$ for a scalar standard complex Gaussian, with $a=|h|^2\le c_j\|z\|^2$. Centering maximizes Gaussian disk mass (integrate concentric disk level sets). Thus $b_j\ge e^{-t/(1-c_j)}\ge e^{-t}-c_j$ for $c_j<1$. The last difference is maximized at $t=-(1-c_j)\log(1-c_j)/c_j$ for $0<c_j<1$. This proves the lower bound after summation.
 
For the upper bound, when $a<t$ removing the contraction can only increase escape probability by convexity of the disk containing its starting point. For unit variance the translated tail $T(a)$ satisfies
$$
 T'(a)=e^{-a-t}\sum_{k\ge0}\frac{a^k t^{k+1}}{k!(k+1)!}
 \le t e^{-(\sqrt t-\sqrt a)^2}.
$$
This follows by expanding the Gaussian density in polar coordinates, integrating the equal powers over angle and differentiating the resulting Poisson mixture of gamma tails. The inequality retains the diagonal terms of the square of the exponential series for $e^{\sqrt{at}}$. For $t\ge1$ and $a<t/4$, use $t(t+1)e^{-t/4}<12$ (separate the two powers). For $a\ge t/4$ and $t\ge1$ use $1\le8a/(t+1)$. If $t\le1$, use $T'\le1$ while $a<t$, and $1-e^{-t}\le t\le a$ otherwise. Hence $b_j\le e^{-t}+12a/(t+1)$, proving (4).

Here are three consequences, with $0\le t\le L$.

* For any fixed projection as above, $\Pr(S_t<1/2\mid z)\le e^{-\mu_t/16}$. Apply (3) with $s=1/2$ and (4), using $e^{-1/2}<5/8$ and $\mu_t\ge 2^{36}$.
* Under $q_i$, $\|S-1\|_2\le 1.01/\sqrt\mu$. Condition on the full first coordinate and apply (3)–(4). The ratio $\|z\|^2/(L+1)$ has mean one and second moment at most two. Thus $\|N_L-\mu\|_2\le\sqrt{\mu+12}+1+2+12\sqrt2$.
* For a fixed two-plane projection with $\|z\|^2\le2L+5$, the event $G=\{1/2\le S\le2\}$ has conditional failure probability at most $9/\mu$. Indeed $\|N_L-\mu\|_2\le\sqrt{\mu+120}+122$ and failure implies a deviation of at least $\mu/2$.
## 3. Preliminary allocation with a fallback

Inspect thresholds $t_j=\max(0,L-j)$ in order, $0\le j\le\lceil L\rceil$. At the first one with $S_{t_j}\ge1/2$, use
$$
                   R_i^0=q_{i t_j}/S_{t_j}.
$$
The last threshold always works. We have pointwise normalization with weights $p_i$. For $\delta=4/\sqrt\mu$,
$$
 |\mathbb E R_i^0-1|\le\delta,\qquad
 |\mathbb E[(R_i^0-q_i)(Q-m_i)]|\le\delta D_i.                             \tag{5}
$$
First use just $q_i{\bf1}_{S\ge1/2}/S$, taking the ratio as zero off that event. The multiplier differs from one by at most $2|S-1|$. The second consequence of (4) and Cauchy–Schwarz give a cost at most $2.02/\sqrt\mu$ for either estimate, measured in the indicated units. On a later branch $j\ge1$ the multiplier of $q_{i t_j}$ is at most two. The preceding test failed with probability at most $\exp(-\mu e^{j-1}/16)$ even conditional on the coordinate $e_i^*Z$, since $t_{j-1}=L-j+1$. Under $q_{i t_j}$, the norm $\|Q-m_i\|_2$ is bounded by $(1+j)D_i$. This follows from the two moment formulas and $|e_i^*Ye_i|\le D_i$. Thus both remaining costs are bounded by
$$
 2\sum_{j\ge1}(1+j)\exp(-\mu e^{j-1}/32)<1/\sqrt\mu .
$$
For instance use $e^{j-1}\ge j$, $e^{-\mu/32}\le1/\mu$, then the geometric series. On $G$ the original allocation satisfies $R_i^0\ge q_i/2$.

## 4. A two-coordinate reserve

Call a pair good if $|\langle e_i,e_j\rangle|\le h=1/[64(L+1)]$. For a good pair there is a scalar density $H_{ij}=H_{ji}$ with
$$
 \mathbb E H_{ij}=1,\quad 0\le H_{ij}\le2q_iq_j{\bf1}_G .
$$
Also, for every Hermitian $Y$,
$$
        \mathbb E[q_iq_j{\bf1}_G |Q|]\ \ge\ \max(D_i,D_j)/128.             \tag{6}
$$
Use orthonormal coordinates in the pair plane starting with $e_i$. Let $B$ require both powers to lie in $[L+1/8,L+17/8]$. Then $X_i,X_j\ge L$, since the second coordinate power changes by at most $(2h+h^2)(L+17/8)<1/8$ on replacing the second axis by $e_j$ up to phase. The mass $e^{2L}\Pr(B)=b^2$ has $b=e^{-1/8}(1-e^{-2})>3/4$. By (4) and its third consequence, $e^{2L}\Pr(B\cap G)\ge b^2(1-9/\mu)>1/2$. Use the normalized indicator of $B\cap G$ for $H_{ij}$, fixing one ordering per edge.

Here is a norm calculation conditional on $B$. The two independent truncated powers have common mean $m\ge L+1/2$ and variance $\sigma^2\ge1/4$. Indeed the mean shift above $L+1/8$ is $1-2/(e^2-1)$ and the variance is $1-4e^2/(e^2-1)^2$. All phases remain independent and uniform. Diagonalize $Y$ on the orthogonal complement, leaving the first two axes fixed. Write $Q$ as seven orthogonal real summands in $L^2$:

1. its mean,
2. the two centered diagonal terms in the plane,
3. the centered complementary quadratic,
4. the real cross term between the two axes,
5. the two real cross terms from these axes to the complement.

Orthogonality follows by independence and phases. The diagonal variance in either selected coordinate is at least a quarter of its squared coefficient. The complementary diagonal variance equals the squared Frobenius norm on that block. The cross terms have second moments $2m^2 |Y_{12}|^2$, $2m\sum_{k>2}|Y_{ak}|^2$ for $a=1,2$. As $m^2,m\ge(1+L)/4$, this gives $\|Q\|_{2,B}\ge D_i/2$.

Each of the seven terms has fourth norm at most twice its second norm. For a truncated centered power use the bound two on its absolute value and $\sigma^2\ge1/4$. For a centered Gaussian quadratic the fourth moment is $3(\sum\lambda_k^2)^2+6\sum\lambda_k^4$. For the two-axis cross term the fourth-to-squared-second ratio is $\tfrac32(1+\sigma^2/m^2)^2$. Here $\sigma^2\le1/2$ by the displayed formula and $m\ge1/2$, giving a ratio at most $27/2$. For the remaining mixed terms the ratio is $3(1+\sigma^2/m^2)\le9$, by conditioning on the selected coordinate. Zero terms may be dropped. The triangle and Cauchy–Schwarz inequalities give $\|Q\|_{4,B}\le 2\sqrt7\,\|Q\|_{2,B}$. Interpolation gives $\mathbb E_B |Q|\ge\|Q\|_{2,B}/28$. Discarding $G^c$ costs at most $3\|Q\|_{2,B}/\sqrt\mu$. Therefore the left side of (6) is at least
$$
 b^2(1/28-3/\sqrt\mu)D_i/2\ \ge\ D_i/128.
$$
Interchanging the two rays in this proof gives the other bound on the **same** left side. The two auxiliary boxes need not be identical.

## 5. Omitting near-parallel pairs

The total $p$-weight of bad neighbors of any vertex, including itself, is at most $\kappa=1/(dh^2)\le 8192/\mu<1/100$, since $\sum p_j|\langle e_i,e_j\rangle|^2=1/d$ and $(L+1)^2 e^{-L}\le2$. We need a routing rule that respects the different norms $D_i$. A correction originally intended for an edge $(i,j)$ will sometimes pass through a third ray $k$. A general matrix for $i$ need not be inexpensive in $D_k$. Instead solve the weighted graph equation, controlling variation of the norms along the omitted edges as follows.

For an array $u_i$ let $(Tu)_i=\sum_{j\ {\rm bad\ for}\ i}p_j(u_i-u_j)$. The weighted sum of $Tu$ vanishes. On scalar arrays $\|T\|\le2\kappa$. On matrix arrays use the norm
$$
       \|u\|_*=\max_i \sup_{Y\ne0}\frac{|\operatorname{tr}(Y u_i)|}{D_i(Y)} .
$$
Since $D_j\le\sqrt{1+L}\,D_i$ (the two off-diagonal blocks occur in $\operatorname{tr}Y^2$), the operator norm of $T$ is at most
$$
 \kappa(1+\sqrt{1+L})\le8192(L+1)^3 e^{-L}/\mu\le 32768/\mu<1/100 .
$$
The last maximum follows by differentiation. Thus for weighted-mean-zero data $x$, the array $u=(I-T)^{-1}x$ has weighted mean zero, norm at most $1.02$ times that of $x$, and satisfies
$$
             \sum_{j\ {\rm good\ for}\ i}p_j(u_i-u_j)=x_i.                  \tag{7}
$$

## 6. Two repairs

Use (7) first for $x_i=1-\mathbb E R_i^0$. These have zero weighted mean and absolute value at most $\delta$. On good edges put $g_{ij}=(u_i-u_j)H_{ij}$, and use zero elsewhere. Then $g_{ji}=-g_{ij}$ and $R_i^1=R_i^0+\sum p_j g_{ij}$ has expectation one, preserving pointwise weighted normalization. The change has absolute value at most $12\delta q_i{\bf1}_G$, because $|u_i-u_j|\le3\delta$ and $S\le2$ on $G$.

Put $B_i=M_i-\mathbb E R_i^1 W$. Their weighted sum is zero by (2)'s target and normalization. For every test, since $\mathbb E(R_i^1-q_i)=0$,
$$
 \operatorname{tr}(YB_i)=-(L/d)\operatorname{tr}Y-\mathbb E[(R_i^1-q_i)(Q-m_i)].
$$
The first term has absolute value at most $(L/\sqrt d) D_i\le D_i/\sqrt\mu$, by $L e^{-L/2}\le1$. Combining (5), the change bound, and the variance formula gives $\|B\|_*\le14\delta$.

Solve (7) for these matrix data, denoting the solution by $U$. Then
$$
 |\operatorname{tr}Y(U_i-U_j)|\le 30\delta\max(D_i,D_j)
 \le3840\delta\,\mathbb E[q_i q_j{\bf1}_G |Q|]
$$
on every good edge. The right side is the support function of the set of matrices $\mathbb E f W$ with $|f|\le3840\delta q_i q_j{\bf1}_G$. This set is compact convex by weak-star compactness of the unit ball of $L^\infty$ and integrability of the weighted matrix entries. Separation gives a measurable real $f_{ij}$ with this bound and moment $U_i-U_j$. Choose once per unordered pair, negate for the reverse and set bad-edge functions to zero.

Finally set $R_i=R_i^1+\sum p_j f_{ij}$. Its weighted sum stays one and (7) gives exactly the required moments. Its total change from $R_i^0$ is bounded by $(12+7680)\delta q_i{\bf1}_G$, less than $q_i/2$ on $G$ since $\sqrt\mu>2^{18}$. Off $G$ nothing changes. Hence these are nonnegative, and on a common exceptional null set they may be replaced by the prior responses. No condition on the scalar Gaussian expectation is required after the final matrix repair. This proves (1).
