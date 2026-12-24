# 3. The unconditional rectangle estimate

Write $\beta=2b$ for the coefficient multiplying the half trace. Set
$$
 L(\beta)=\beta^{2/7},
 \qquad m=\min(R,T),\qquad P=2(R+T).
$$
We prove for $\beta\ge 1$, with an absolute C, in every free-box limit and every infinite-volume Wilson Gibbs state,
$$
 \max\left\{|\mathbb E W(R,T)|,\ \tfrac1{27}
 \|\mathcal L(U_{\partial(R,T)})-\mathrm{Haar}\|_{\rm TV}\right\}
 \le \exp\left[-\frac P\beta
 \left(\frac{3}{4\pi}\log\min(m,L(\beta))-C\right)\right].
 \tag{12}
$$
Here TV is the supremum on events, W the scalar part of the loop product, and both side lengths are positive integers. This is a one-loop estimate. In the estimate of [Huai-Ming Yu, contribution 4731](https://github.com/OpenRSI-Foundation/physics-commons/issues/4731) the cutoff is $\beta^{1/4}$. We use the score, taper and harmonic argument of [Yu, sections 2, 3, 7 and 8](https://github.com/hmyuuu/OP/blob/8bdff4f10e22a063d820ef467ec957f3a7aea78a/problems/PC-141-YM-C2/proof.md). The change is to minimize the frame cost on the frozen plane, then compare to cell fillings only after removing the conditional expectation. This avoids the raw-energy cost $K^4/\beta$ in the leading estimate.

## Frozen plane cost

For large $K=\lfloor\min(m,L(\beta))\rfloor$, number positive coordinate links of each side of length D by $j=0,\ldots,D-1$. Use the transverse square of radius $k=\lfloor\min(K,j,D-1-j)/8\rfloor$ when $k\ge2$. Unfreeze all links parallel to that side across the same one-step slab at transverse sites $|x|_\infty<k$. Freeze the rest, denoting this information by $\mathcal F$. On opposite sides sets are separated by at least $m-2K/8$. Slabs at different steps on a side share no plaquette of varying links. Two sets at perpendicular sides cannot share a vertex, since the two positive distances to the common corner would each be at most one eighth of the other. This also covers the rims. Consequently each set contains precisely its central loop link and the varying laws factor given $\mathcal F$. The lower and upper transverse links in those squares are frozen.

In a slab denote the parallel links by $V_x$, lower transverse links by $B_{xy}$ and upper ones by $T_{xy}$. Sum once over each transverse bond of the square, including the rim. Put
$$
 Q_{xy}=V_x T_{xy} V_y^* B_{xy}^*,\qquad G_e=\sum_{xy}(1-\operatorname{sc} Q_{xy}),\qquad
 h_x=\left(\log\frac{k}{\max(1,|x|_2)}\right)_+,\quad H=\log k ,
$$
$$
 J_e=\min_g\sum_{xy}\big[h_xh_y+(h_xh_y)^2\big]|1-g_xB_{xy}g_y^*|^2 .
$$
The minimum over lower-plane frames depends only on frozen data and is continuous. Work at any minimizing frame for the fixed data, absorbing endpoint rotations in the observed central link by orthogonal factors.

For each unit imaginary I differentiate the density along $V_x\mapsto e^{th_xI}V_x$. Write $S_I$ for the log density derivative and $D_I$ for differentiation. With $L_x=h_x I$ and $M=B_{xy}h_yI B_{xy}^*$ in the minimizing frame the negative second derivative of the scalar part is
$$
 (\operatorname{sc} Q_{xy})|L_x-M|^2+
 2\operatorname{sc}(Q_{xy}\operatorname{Im}(ML_x)).
$$
The squared norm is at most $(h_x-h_y)^2+4h_xh_y|1-B_{xy}|^2$. The last term costs at most $C[(h_xh_y)^2|1-B_{xy}|^2+1-\operatorname{sc} Q_{xy}]$ since $|\operatorname{Im}(ML_x)|\le 2h_xh_y|1-B_{xy}|$. The Dirichlet sum of h is $2\pi H+O(1)$ by comparing the two squared forward differences at radius r to $r^{-2}+O(r^{-3})$, summing on unit squares and bounding the two rims separately. Invariance of Haar gives $\mathbb E_* S_I^2=-\mathbb E_* D_I^2\log \rho$ for the conditional density. Thus the three coordinate scores have Gram matrix bounded by $\beta D_e$ times the identity, with
$$
 D_e=2\pi H+C(1+J_e+\mathbb E_* G_e).
$$

For clarity, take real spherical harmonics of degree l on the unit quaternions. They have dimension $d_l=(l+1)^2$ and negative Laplacian eigenvalue $c_l=l(l+2)$ by homogeneous harmonic polynomials. Left translations give an orthogonal action $\rho_l$ with generators $X_a$ satisfying $\sum\|X_a v\|^2=c_l\|v\|^2$ by the orthonormal tangent frame. For a unit w put $Y=\rho_l(V_0)w$, $v=\mathbb E_*Y$. Integration by parts gives $\mathbb E_*[(Y-v)S_a]=-HX_a v$. The score Gram bound, applied to each component, yields $H^2 c_l\|v\|^2\le\beta D_e(1-\|v\|^2)$. Hence the conditional operator norm on degree l for the entire loop is at most
$$
 B_l=\prod_e(1+c_l\lambda_e)^{-1/2},\qquad
 \lambda_e=H^2/(\beta D_e)\le1 .
$$
Reversals give adjoints. Degree one bounds the conditional absolute mean of the scalar observable by $B_1$. For $\sum\lambda_e<2$ we have $27B_1\ge1$. Otherwise concavity of log gives $(1+c_l\lambda)/(1+3\lambda)\ge(d_l/4)^\lambda$ on $[0,1]$ for $l\ge1$. Thus $\sum_{l\ge1}d_l B_l^2\le16B_1^2$. Evaluation at the identity has norm $\sqrt{d_l}$ by invariance and integration. Consequently the conditional law minus Haar has an $L^2$ density of norm at most $4B_1$ by orthogonality and density of polynomials. In both cases TV is at most $27B_1$.

Since $H^2/\beta$ is bounded, $\log(1+x)\ge x-x^2/2$ and $H^2/(2\pi H+v)\ge H/(2\pi)-v/(4\pi^2)$ give
$$
 \log B_1\le -\frac{3P}{4\pi\beta}\log K+
 \frac C\beta\left(P+\sum_e J_e+\mathbb E[\sum_e G_e\mid\mathcal F]\right).
 \tag{13}
$$
Here $\sum H\ge P\log K-CP$ because on each side the loss at the ends is bounded by a constant per edge plus $2\log K+2\sum_{i=1}^K\log(K/i)=O(K)$ and $D\ge K$. Conditional Jensen in (13) reduces the remaining task to the ordinary exponential moment of $\sum(J_e+G_e)$ with coefficient $C/\beta$.

## Comparison after conditioning

Group the edges of a side into consecutive chunks of length K, with the last possibly shorter. Put $d=\lfloor\eta\sqrt K\rfloor$ with $\eta>0$ a sufficiently small fixed numerical constant and take a cube of radius $A=d\lceil 2K/d\rceil$ around the low-coordinate endpoint of the chunk. For large K all its test squares and crossings fit inside and $2K\le A\le3K$. Each chunk has its own grid centered there. In that cube compare U to the field $\widehat U$ from (8), in the common frame given by (2), choosing the vertical forest direction z parallel to the side of the loop. The square links are all transverse for this choice. On each lower square choose an additional planar gauge making horizontal links of $\widehat U$ and vertical links of its center column 1. Apply it to both fields on this square. This is an admissible competitor for the pointwise minimum $J_e$ even though $\widehat U$ may depend on unfrozen links. It was never used to differentiate a conditional law.

In a row, the squared distance of a vertical link of $\widehat U$ at offset i from 1 is at most $2|i|$ times the row sum of the filled plaquette deficits by telescoping. Since $\sum_{i=1}^k i\log^p(k/i)\le C_p k^2$ for $p=2,4$, comparison by squared triangle inequality gives
$$
 J_e\le C k^2 E_{\rm square}(\widehat U)
       + C\log^4 K\sum_{\rm square\ links}|U^g-\widehat U|^2 .
$$
The lower planes in one chunk are distinct. The crossing plaquettes also have bounded multiplicity. Therefore (2), (8) imply
$$
 \sum_{\rm chunk}(J_e+G_e)
 \le C(K^2 Q_A+d^2\log^4 K\, E_A+E_A)\le CK^2 X_A .
 \tag{14}
$$
The last inequality uses $d^3\log^4 K\le C K^2$. These estimates remain valid when a transverse plane coincides with a pinned plane.

## Coloring and scales

Use different colors on the four sides and take chunk index modulo $\lceil100 K\rceil$ on each side. The buffers of radius $2A^2$ are disjoint and strictly separated within a color since their diameters are at most $36K^2$. For a fixed color apply (9) by successive conditioning, as other same-color variables are measurable outside the current buffer. Hölder over the $N=4\lceil100K\rceil$ colors uses $\lambda=CNK^2/\beta\le c\beta$ for large K. In particular no unconditional independence of the buffers is presumed. For at most $2P/K$ chunks the resulting bound is
$$
 \log\mathbb E\exp\left(\frac C\beta\sum_e(J_e+G_e)\right)
 \le \frac{C' P}\beta\left(1+\frac{K^4(1+d^{-2}\log\beta)}{\beta d}\right)\le\frac{C'' P}\beta .
$$
Indeed $d\asymp\sqrt K$, $K^{7/2}\le\beta$, and $K^{5/2}\log\beta/\beta\le\beta^{-2/7}\log\beta$ is bounded, even when the short side cuts off K well below $\beta^{2/7}$. The choice of $\eta$ makes $\beta/d^7\ge\eta^{-7}$ sufficiently large for (1). Finally $A/d\to\infty$ verifies (9).

Together with (13) and the floor loss at most $\log2$, this proves (12). A bounded K, including one, is covered by increasing C. At fixed rectangle and coupling all needed buffers eventually fit in any exhausting free boxes. Pass to the limit on continuous tests, using regularity to write TV as the supremum over continuous tests with values in $[0,1]$. The same local argument works under the Gibbs specification.

For $m\ge\max(L(\beta),\beta^{1/4})$ the change in the logarithm compared to the stated cutoff of Yu is
$$
 \frac1{28}\log\beta.
$$
It diverges as the coupling coefficient tends to infinity. There are unspecified additive constants in both bounds. The asymptotic leading coefficient of $\log\beta$ in the saturated bracket changes from $3/(16\pi)$ to $3/(14\pi)$. No numerical crossover or improvement of an explicit finite-coupling certificate is asserted. For any fixed $\beta$ this estimate still saturates in the short side.
