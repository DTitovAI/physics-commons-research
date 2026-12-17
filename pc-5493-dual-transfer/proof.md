# A one-scale test, a logarithmic cost and a symmetry obstruction for stationary SQG

## 1. Setting and results

Consider the mean-zero real SQG field on the side $\lambda$ torus with normalized volume, $\Lambda=(-\Delta)^{1/2}$, $u=\nabla^\perp\Lambda^{-1}\theta$, $\nabla^\perp=(-\partial_2,\partial_1)$, and
$$
 d\theta=[-u\cdot\nabla\theta-\nu\Lambda^2\theta-\alpha\Lambda^{-2\gamma}\theta]dt
 +\sum_i g_i\,dW_i.
$$
Use the stationary solutions, forcing and limits of [PC-5493](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5493), in particular $0<c_-\le c:=\alpha/\nu\le c_+<\infty$ and fixed $\gamma\ge0$. All assertions concern any such stationary laws prior to imposing weak anomalous dissipation (WAD). Write
$$
 W=\alpha\mathbb E\|\Lambda^{-\gamma}\theta\|_2^2+
      \nu\mathbb E\|\Lambda^{1/2}\theta\|_2^2 .
$$
The existence question is whether $W\to0$ can be achieved. This note gives an equivalent signed transfer test and quantitative necessary conditions. It does not construct a family achieving WAD.

Take angular frequencies $k\in(2\pi/\lambda)\mathbb Z^2\setminus\{0\}$, with normalized Fourier coefficients. Let
$$
 J_k=\tfrac12\sum_i |(g_i)_k|^2,\quad
 D_k=(\nu|k|^2+\alpha |k|^{-2\gamma})\mathbb E|\theta_k|^2,\qquad
 \varepsilon=\sum J_k,\quad \eta=\sum J_k/|k|.
$$
The two input totals are positive and fixed. For any $K>0$ define
$$
 I_K=\sum_k J_k/(K+|k|),\qquad
 F_K=\mathbb E\langle (K+\Lambda)^{-1}\theta,\ u\cdot\nabla\theta\rangle .
$$
Angle brackets denote the real volume-averaged pairing.

**Theorem 1.** With $C$ independent of box and dissipation parameters,
$$
 C^{-1}\min(1,K^{-1})W\le I_K-F_K\le C\max(1,K^{-1})W .          \tag{1}
$$
In particular WAD is equivalent to $F_1/I_1\to1$. There exist $b>0$, $A>1$ independent of parameters such that
$$
 F_K\ge b\min(1,K^{-1})\qquad(AW\le K\le 1/(AW)).               \tag{2}
$$

Choose a fixed smooth real radial dyadic partition $P_j$ on $2^{j-1}\le |k|\le 2^{j+1}$, summing to the identity off zero. For a field $f$ set
$$
 Q_J(f)=\sum_{j\in\mathbb Z}2^{-|j-J|/4}(1+2^j)\|P_j f\|_3^3,\quad
 B_J=\mathbb E Q_J(\theta).
$$
Compare the law $\mu$ of $\theta$ with its sign reflection $\check\mu$. Put
$$
 d_J=\inf\big(\mathbb E Q_J(\theta-\zeta)\big)^{1/3},
 \qquad \mathcal L(\theta)=\mu,\quad\mathcal L(\zeta)=\check\mu ,
$$
where the infimum runs over arbitrary couplings of the two one-time laws.

**Theorem 2.** For every $J$,
$$
 |F_{2^J}|\le C\min(1,2^{-J}) B_J^{2/3} d_J,\qquad d_J\le2B_J^{1/3}.       \tag{3}
$$
Consequently at **every** dyadic scale in (2),
$$
 B_J\ge c_1>0,\qquad d_J\ge c_2 B_J^{-2/3},                     \tag{4}
$$
and
$$
 \sum_j(1+2^j)\mathbb E\|P_j\theta\|_3^3
 \ge c_3\log(1/W)-C_3.                                          \tag{5}
$$
All constants can depend on the injection bounds, $c_\pm,\gamma$ and the partition. In particular a sign-symmetric stationary law cannot work. Nor can a family approximating sign symmetry at even one scale in the window with $B_J^{2/3}d_J$ vanishing. The statement is about correlations of entire fields, not asymmetry of an individual Fourier coefficient. Mere divergence of the global sum in (5) gives no lower bound at each of the scales in (4). The inverse side of the window uses the dimensionless cubic norm and the direct side the critical $1/3$-derivative cubic scale weight.

## 2. Positive budgets and the resolvent

For the solution class in the question, the stationary balances give $\sum D_k=\varepsilon$ and $\sum D_k/|k|=\eta$. Indeed advection pairs to zero with $\theta$ by incompressibility, and with $\Lambda^{-1}\theta$ since $\nabla^\perp\Lambda^{-1}\theta\cdot\nabla\Lambda^{-1}\theta=0$. The quadratic Itô identities use the two displayed noise totals. With the resolvent test the same calculation yields
$$
 I_K-F_K=\sum_k D_k/(K+|k|).                                    \tag{6}
$$

Here are integrability details at fixed parameters. Set $M=\|\theta\|_2^2$ and $D(\theta)=\nu\|\Lambda\theta\|_2^2+\alpha\|\Lambda^{-\gamma}\theta\|_2^2$. The scalar Itô equation has drift $2\varepsilon-2D(\theta)$ and bracket density at most $8\varepsilon M$. Since $D(\theta)\ge \nu(2\pi/\lambda)^2 M$, stationary polynomial moment bounds follow recursively. More explicitly apply a smooth increasing concave truncation, equal to the identity below $R$ and constant beyond $2R$, to $(1+M)^m$ for integers $m\ge1$. Drop its nonpositive second-derivative term. The expectation of the truncated first derivative times $(1+M)^{m-1}D(\theta)$ is bounded by $C_m\varepsilon\mathbb E(1+M)^{m-1}$. The identity for the bounded function follows by localization, with integrable martingale bracket after truncation and nonnegative dissipative term. Fatou and induction prove the bounds, including $\mathbb E (1+M)D(\theta)<\infty$. For the quadratic tests one can project first and take limits. The velocity is bounded in $H^1$ by the $H^1$ norm of $\theta$. The trilinear pairing on a fixed torus is bounded by $C_{\lambda,K}\|\theta\|_2\|\theta\|_{H^1}^2$ by the two $L^4$ interpolation estimates, also for Fourier truncations of the test function. This justifies (6). For the Hamiltonian the multiplier is bounded at fixed box. The moment estimates give
$\sum_j (1+2^j)\mathbb E\|P_j\theta\|_3^3<\infty$
at fixed parameters by Bernstein on high shells, $\|P_j f\|_3^3\le C_\lambda 2^j\|P_j f\|_2^3$ for $j\ge0$, square summation, and the finite low cutoff.

Write $x=1/|k|$ and $p=2\gamma+2$. Exactly
$$
 W=\sum h_c(x)D_k,\qquad h_c(x)=\frac{x+cx^p}{1+cx^p}.
$$
For $x\le1$ this is comparable to $x$, and for $x\ge1$ to one, uniformly in $c$. Compare to $x/(1+Kx)$, whose ratio to $x/(1+x)$ lies between $\min(1,K^{-1})$ and $\max(1,K^{-1})$. Equation (6) proves (1).

There is a fixed $L$ with $\sum_{|k|\le L}J_k\ge\varepsilon/2$ by the high-frequency forcing bound. Hence
$$
 \frac{\varepsilon}{2(1+L)}\min(1,K^{-1})
 \le I_K\le \max(\varepsilon,\eta)\min(1,K^{-1}).
$$
The fractional deficit is at most $C W\max(K,K^{-1})$, giving (2). The equivalence uses the actual input $I_1$ for each member, with no convergence of the input profile needed.

## 3. A localized trilinear estimate

Let $\mathcal T_K(f,g,h)$ be the symmetric polarization of
$\langle(K+\Lambda)^{-1} f,\nabla^\perp\Lambda^{-1} f\cdot\nabla f\rangle$.
For frequencies $p+q+r=0$ put $a=1/|p|$, $b'=1/|q|$, $d=1/|r|$ and $p\wedge q=p_1 q_2-p_2 q_1$. Its multiplier on ordered triples is
$$
 -\frac{p\wedge q}{6}
 \frac{K(a-b')(b'-d)(d-a)}{(1+Ka)(1+Kb')(1+Kd)}.                 \tag{7}
$$
Indeed the raw multiplier is $-(p\wedge q)a\,d/(1+Kd)$. Sum over the six permutations and use equality of cyclic wedges. In particular a collinear triad or one with two equal lengths makes no contribution.

Place the largest two dyadic indices at $j,j'$ with $j\ge j'\ge l$ the third index. The triangle inequality gives $j-j'\le3$ whenever the product contributes. Write $H=2^j,L=2^l$ and place $p,q$ high, $r$ low. The corresponding block trilinear form is bounded by
$$
 C\,\frac{L}{H}\left(\frac H{H+K}\right)^2\frac K{K+L}
 \|P_j f\|_3\|P_{j'} g\|_3\|P_l h\|_3 .                         \tag{8}
$$
To justify the multiplier bound in physical space, use variables $P=p/H$, $R=r/L$, so $q/H=-P-(L/H)R$. Insert smooth cutoffs equal to one on the three blocks, supported slightly outside them. The scaled high norms are bounded away from zero since $j-j'\le3$. The wedge is $O(HL)$. The high difference $a-b'$ is $O(L/H^2)$ with all scaled derivatives of any fixed order. Use
$$
 a-b'=\frac{2p\cdot r+|r|^2}{|p||p+r|(|p|+|p+r|)}.
$$
Each other difference is $O(1/L)$ with those derivatives. The three inverse denominators have derivative bounds $O(H/(H+K))$ twice and $O(L/(L+K))$ once. This proves the factor in (8) uniformly for the scaled symbol and, for example, all derivatives up to order six. Extend the cutoff symbol periodically in a fixed larger four-dimensional cube. Its Fourier coefficients are absolutely summable with sum bounded by this same factor times a constant, by integration by parts. Each Fourier term translates the first and third blocks, leaving the second fixed. Hölder on normalized volume gives (8) independently of the lattice spacing. This step avoids bounding the absolute Fourier sum by physical $L^3$ norms.

For $K=2^J$ divide (8)'s coefficient by $\min(1,K^{-1})$ and by the three cubic weights $(1+2^j)^{1/3},(1+2^{j'})^{1/3},(1+2^l)^{1/3}$. The result is bounded by
$$
 C\,2^{-(|j-J|+j-l)/2}.                                         \tag{9}
$$
For $K\ge1$ bound the product of weights below by a constant times $H^{2/3}L^{1/3}$. The result is at most $C(L/H)^{2/3}\min(H/K,K/H)$. For $K\le1$ discard the cubic weights. If $H\le K$, use $(L/H)(H/K)^2$. If $H\ge K$ use $\min(L/H,K/H)\le\sqrt{(L/H)(K/H)}$. This proves (9).

Summing (9) with any one index fixed costs at most $C 2^{-|i-J|/4}$ for that index $i$. Indeed split the exponential in two, use $|i-J|\le |j-J|+j-l$ for one half, and sum the other by geometric series, with bounded multiplicity from $j'$. Hölder over triples now yields
$$
 |\mathcal T_{2^J}(f,g,h)|
 \le C\min(1,2^{-J})Q_J(f)^{1/3}Q_J(g)^{1/3}Q_J(h)^{1/3}.        \tag{10}
$$
Sum over the at most six assignments of the functions to the ordered blocks. The proof starts with finite Fourier series and extends by dyadic truncation in $H^1$, using the fixed-box bound in Section 2.

## 4. Reflection and the number of active scales

For any coupling in Section 1, the expected cubic values at $\theta$ and $\zeta$ differ by $2F_K$ because the cubic is odd. Expand their difference into three trilinear forms, each containing one $\theta-\zeta$. Apply (10), then Hölder in probability, and take the infimum. This gives (3). Choosing $\zeta=-\theta$ gives its upper bound on $d_J$. Equations (2)–(3) imply (4). There are at least $2\log_2(1/W)-O(1)$ integers in the window when $W$ is small. Sum (4) using summability of the weights defining $Q_J$ to obtain (5).

One consequence with an additional, explicit hypothesis is a bounded-gap condition on the spectrum. Suppose $\sup_j(1+2^j)\mathbb E\|P_j\theta\|_3^3\le M_*$ uniformly. Choose a fixed integer $m$ with $M_*\sum_{|i|>m}2^{-|i|/4}<c_1/2$. Then every $J$ in the window has an index within $m$ with weighted cubic mass at least $c_1/[2(2m+1)]$. Without that uniform hypothesis the weighted tests (3)–(5) still hold. They do not give a pointwise spectrum.

An elementary failure case can be realized with genuine stationary solutions. For $\lambda=2\pi n$, force the two normalized sine and cosine modes at $(1,0)$ with independent unit Brownian motions. Both input totals are one and all forcing bounds hold. In their span the advection vanishes, and independent stationary Ornstein–Uhlenbeck coordinates of damping $\nu+\alpha$ give a smooth adapted stationary field (use stationary initial data independent of future increments). Here $D$ sits at $|k|=1$, $F_K=0$ and $W=1$. This illustrates the obstruction. It cannot decide existence for other forcing.
