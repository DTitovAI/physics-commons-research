# A latitude on one side, the entire Bloch sphere on the other

## 1. Statement

Consider Problem 82 with the independent erasure distribution, including both single failures and the double failure. Let the joint state be arbitrary, possibly mixed, on a qubit and a finite-dimensional system. Write the reduced density matrix of Alice in its eigenbasis as $\operatorname{diag}((1+r)/2,(1-r)/2)$. The reference purification on two qubits is

$$
 |\psi_r\rangle=\sqrt{(1+r)/2}\,|00\rangle+\sqrt{(1-r)/2}\,|11\rangle,\qquad 0\le r\le1.
$$

Use this eigenbasis for Alice's axis. If her reduced state is maximally mixed the axis may be chosen freely, once for all settings.

**Theorem.** Suppose all nontrivial Alice projective settings have the same absolute axial component $k$. Their azimuths are arbitrary. Bob can use arbitrary binary POVMs. There is a local model for the full observed table in each of the following ranges.

| Efficiency | Sufficient range for every $r$ |
| --- | --- |
| $2/3$ | $0\le k\le5/7$ |
| $33/50$ | $0\le k\le1411/1889$ |

In fact for $1/2\le k\le1$ it suffices that

$$
 \sqrt{(1-r^2)(1-k^2)}\le 1-k+\delta(1-rk),
 \qquad \delta=(1-\eta)/\eta. \tag{1}
$$

There is no cardinality limit. For two qubits the roles may be exchanged. Further independent thinning gives all smaller efficiencies. The range is sufficient, with no optimality assertion.

**Reduction, including mixed states.** Purify the given state by adding an environment to Bob. Across Alice versus Bob plus environment the Schmidt rank is at most two. There is an isometry $J$ from the reference qubit into Bob plus environment taking its basis vectors to the Schmidt vectors there. At rank one choose an unused orthogonal vector, enlarging the environment if necessary. Then $I\otimes J$ takes the reference purification to this larger pure state. Replace each Bob effect $F$ by $J^*(F\otimes I)J$. These are binary qubit effects and reproduce all ideal joint probabilities and marginals. The identity compresses to the identity, so this works unchanged for all erasures. At rank one the joint state is a product and locality in fact holds without any axis restriction.

A binary qubit effect with eigenvalues $v\le u$ is realized by outputting zero surely with probability $v$, measuring its upper eigenprojector with probability $u-v$, and outputting one surely otherwise. Preserve erasures by postprocessing only conclusive signs of the corresponding projective setting, using any allowed dummy direction in a constant branch. Thus Bob reduces to projectors, and Alice may use arbitrary binary effects whose nondegenerate eigenaxes obey the same condition. Local randomization among covered settings is allowed.

## 2. The budget for a balanced pair of Alice outputs

Relabel Alice separately so that her axial component is $+k$. Work first with projective measurements. Denote their azimuths by $\alpha,\beta$ with Bob's azimuth reflected to account for the sign of the $yy$ correlation. Let $z$ be Bob's axial component and $a,b\in\{-1,1\}$. In units of $\eta^2$, set

$$
 H=\sqrt{(1-r^2)(1-k^2)},\quad h=H\sqrt{1-z^2},\quad
 P_a=(1+a rk)/2,\quad p_b=(1+b rz)/2,\quad q=1-rk .
$$

The Pauli correlations along the three axes are $(\sqrt{1-r^2},-\sqrt{1-r^2},1)$. The target in these units is

$$
 D_{ab}=T_{ab}+ab\,h\cos(\alpha-\beta)/4,\qquad
 T_{ab}=(1+a rk+b rz+ab kz)/4,
$$


$$
 D_{a\varnothing}=\delta P_a,\quad D_{\varnothing b}=\delta p_b,\quad
 D_{\varnothing\varnothing}=\delta^2 .
$$

The total mass is $(1+\delta)^2$. If $H=0$, the table is independent of Alice's azimuth and has constant Alice marginal. Sample her answer in advance and let Bob sample the corresponding conditional row. Hence assume $H>0$.

For each Bob answer define

$$
 U_b=2\min_a T_{ab}=p_b-\tfrac12 k|r+bz|.
$$

Both signs of the azimuthal cosine are physically possible, so $U_b\ge h/2$. Also $\sum_b U_b=1-k\max(r,|z|)$. An amount $U_b$ of Alice-balanced mass could be used in this column before accounting for the cosine.

## 3. One shared population for every Bob direction

Use the planar form of the rejection idea of Gisin and Gisin. For a uniform shared angle $\phi$, each side returns the sign of the cosine of its own angle minus $\phi$. One designated side accepts with probability $(7\pi/22)$ times the absolute value of its cosine and otherwise returns $\varnothing$. The prefactor is smaller than one and makes the mean acceptance $(7\pi/22)(2/\pi)=7/11=1/(1+d)$ where $d=4/7$. The accepted correlation is $\cos(\alpha-\beta)$, by integrating a cosine against a shifted sign of cosine. The accepted signs and the other sign on rejection are balanced by $\phi\mapsto\phi+\pi$.

Reserve mass $(1+d)H$ for this experiment. Designate Bob as rejecting side with probability $\lambda$, otherwise Alice. Put

$$
 L=1+\lambda d,\qquad e=(1-\lambda)d .
$$

Alice always follows the designated rule, independently of Bob's choice. Her conclusive mass is $LH$, equally divided, and her erasure mass is $eH$.

Bob alone decides whether to use the planar rule, with probability $h/H$ independent of the angle and designation. On this branch the conclusive table is $h(1+ab\cos(\alpha-\beta))/4$. The single-erasure masses are $eh/2$ per Bob sign and $(L-1)h/2$ per Alice sign. There is no double erasure on this branch.

On the complementary branch Bob chooses an answer $j=+,-,\varnothing$ with probabilities proportional to $x_j$, independently of the angle and designation. The numbers $x_j$ sum to $L(H-h)$, the conclusive Alice mass on that branch. If it is zero the branch is absent. Each column receives $x_j/2$ per Alice sign and $e x_j/L$ in her erasure row.

Subtract both branches. The cosine cancels. The residual is entrywise nonnegative provided

$$
 0\le x_b\le U_b-h/2,\quad e(h/2+x_b/L)\le\delta p_b,
 \quad (L-1)h+x_\varnothing\le\delta q,\quad e x_\varnothing/L\le\delta^2. \tag{2}
$$

Crucially the residual is independent of $\alpha$, and its row sums are $(1+\delta)P_a-LH/2$ and $(1+\delta)\delta-eH$, independent of Bob. Thus sample a constant Alice answer with these residual masses and let Bob use the normalized row for his setting. Zero rows are skipped. The reserved and residual masses together become a probability model upon multiplication by $\eta^2$. No setting of the remote party is used to sample a local answer.

## 4. Fitting the masses

In both cases fill the two conclusive columns first, up to the specified caps, putting the rest in $x_\varnothing$. We have $1/2\le\delta\le17/33$, $d=4/7$ and $H\le q$ by $q^2-H^2=(r-k)^2$.

**Case $k\le1/2$.** Take $e=1/2$, $\lambda=1-1/(2d)$, $L=1+d-1/2=15/14$. Use the caps $U_b-h/2$. The Alice-erasure inequalities for conclusive $b$ follow from $e\le\delta$, $L\ge1$, $U_b\le p_b$. Moreover

$$
 (L-1)h+x_\varnothing
 =\max\{(L-1)h,LH-\textstyle\sum_b U_b\}\le\delta q.
$$

Indeed the first term is at most $q/2$. For the second, Cauchy–Schwarz gives

$$
 LH+rk/2\le\sqrt{L^2(1-k^2)+k^2/4}\le 3/2-k .
$$

For the last step set $L$ to $15/14$. The difference of the squared right and left sides is decreasing on this interval and equals $1-675/784-1/16>0$ at $1/2$. Finally $e x_\varnothing/L\le\delta^2$.

**Case $k\ge1/2$.** Take $\lambda=0,L=1,e=d$. Set $V_b=\min(U_b,\delta p_b/d)$ and use caps $V_b-h/2$. They are nonnegative since

$$
 h\le\sqrt{1-k^2}(1-r|z|),\qquad
 d\sqrt{1-k^2}\le (4/7)\sqrt3/2<1/2 .
$$

Thus $d h/2\le\delta p_b$. The functions $V_b$ are concave in $z$ as minima of concave functions. At $z=\pm1$, $U_b=(1-k)p_b\le\delta p_b/d$, so $\sum V_b\ge1-k$ everywhere. The remaining mass is

$$
 x_\varnothing=\max\{0,H-\textstyle\sum_b V_b\}
 \le \max\{0,H-1+k\}.
$$

It is at most $\delta q$ by (1) and at most $\sqrt2-1<7/16\le\delta^2/d$. This proves all of (2).

To obtain the uniform range in the second case maximize $H+\delta rk$ in $r$ by Cauchy–Schwarz. The square of the required upper bound minus the squared maximum is

$$
 (1+\delta-k)^2-(1-k^2+\delta^2 k^2)
 =(1-k)\{2\delta+\delta^2-(2-\delta^2)k\}.
$$

Substituting the two efficiencies gives the fractions in the statement.

## 5. What remains

For finitely many settings the local random responses can be sampled in advance, giving convex combinations of deterministic ternary strategies. Consequently no Bell tensor beats the stated local bound in this class. The proof reproduces erasures in the observed table and imposes no click-rate restriction on individual deterministic strategies.

At $k=9/10,r=3/4$ and $z=1$, $h=0$, the balanced conclusive capacity is $1-k$. Even after using the entire permitted Bob-erasure capacity the sum $1-k+(17/33)(1-rk)$ is less than $H$. This obstructs the displayed balanced-population construction. It gives no nonlocality witness. In particular, different polar angles on the same side cannot simply be combined by changing hidden weights after the setting is chosen.

Background on rejection sampling with detector losses is [Gisin and Gisin (1999)](https://arxiv.org/abs/quant-ph/9905018). For the two-setting benchmark see [Eberhard (1993)](https://pubmed.ncbi.nlm.nih.gov/9909100/) and [Larsson and Semitecolos (2000)](https://arxiv.org/abs/quant-ph/0006022). The common population, idle allocations and scope test above are derived explicitly here.
