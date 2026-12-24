# 4. Two noisy slice trials with a nonvanishing conditional variance

Retain $R$ and $S$ from [section 3](3-frame.md). Take $R$ sufficiently large. The staggered squares and the two scalar functions below are based on [Yu, issue 4684](https://github.com/OpenRSI-Foundation/physics-commons/issues/4684). The connecting paths, smoothing, field interpolation and estimates at this scale are important.

## 4.1. Definition

Work at $t=0$. For $0\le i,j<R$, take the square based at $(2R+i,i,j)$ with successive sides $+x,+y,-x,-y$, each of length $4R$. Write $W_{ij}$ for its word. The squares are edge-disjoint. At fixed $j$ the horizontal sides are on distinct rows, and the vertical sides are on distinct columns. From the origin take the first fan of section 2.2 with $s=R$, then another $2+i$ positive $x$ steps to the base of the square. Denote this connector by $P_{ij}$. The last lanes are disjoint. All connector edges precede their own bottom sides and avoid every square edge. Indeed a final lane can meet a bottom row at its own label only, and the earlier transverse fan edges have $x<2R$. By (5), if $n_e$ counts connectors through one edge then
$$
             \sum_e n_e^2\le C R^4 .
$$
Each connector has length $O(R)$ and $O(1+\log R)$ straight pieces.

On the ambient noisy links of section 1, evaluate all words at $V$ with adjoints on reverse steps. For a matrix $A$ let $\mathcal D(A)$ be the traceless part of $(A-A^*)/(2i)$. Put
$$
 Z=\frac{\sqrt b}{R^2}\sum_{ij}
       \mathcal D\big(P_{ij}(V)W_{ij}(V)P_{ij}(V)^*\big),\qquad
 G_+=\|Z\|,\qquad G_-=\lambda_{\rm mid}(Z).
$$
The two time-zero trials are $f_\pm(U)=\mathbb E_\xi G_\pm(U+\xi/\sqrt b)$, with the application of $p$ understood in the functions $G_\pm$. They are continuous bounded at fixed $b,R$, gauge invariant by covariance and noise invariance, and have the indicated charge parities since $Z$ goes to $-Z^T$ under conjugation. Both scalar functions are 1-Lipschitz in the matrix norm, including at ties, by the triangle inequality and the eigenvalue min-max principle.

## 4.2. Cost

In either case,
$$
 \mathbb E_U\operatorname{Var}_\xi G_\pm
 \le C(1/R+R/b)\le C/R. \tag{11}
$$
For the Gaussian Poincaré bound in (1), a square edge contributes at most $C\sqrt b/R^2$ to the derivative norm since the matrices are contractions and the derivative of $p$ is bounded. There are $16R^3$ such edges. For a connector derivative replace $W$ by $W-I$ exactly since $\mathcal D(PP^*)=0$. Equation (2) on the square and (3) give $\mathbb E\|W_{ij}(V)-I\|^2\le CR/b$. Consequently the root mean square of the derivative for connector edge $e$ is at most
$$
 C\frac{\sqrt b}{R^2}\,n_e\sqrt{R/b}.
$$
The sum of the expected squared derivative norms is at most $C(b/R+R)$, proving (11). One may apply the coordinate bounds directly at almost every differentiability point of the Lipschitz composition. This avoids any eigenvector derivative at multiple eigenvalues. For any disjoint spatial translates and any coefficients, the conditional noise variance in (1) sums with squared coefficients. This holds for complex coefficients by treating real and imaginary parts separately.

## 4.3. Response to the tube change

Compute in the tree coordinates of section 3, including transport of the independent ambient noises to those coordinates. Conditional on $U$ this preserves their standard joint law. Each changed time-zero link has its noise multiplied on the left by the same unitary as the link. This preserves the Gaussian factor and gives **exactly** the same left multiplication on the noisy contraction by equivariance. The exterior and tree coordinates are unchanged. Write $Z(h,B)$ in these coordinates.

The connectors see no changes. A square sees exactly $3R$ changed bottom links in the positive direction, with $w=1$. Its top row is outside the support of $w$. We claim
$$
 \mathbb E\sup_{\|B\|\le3,\,0\le h\le\delta}
 \left\|\partial_h Z(h,B)-B\right\|
 \le C\left((1+\log R)\sqrt{R/b}+\delta/\sqrt b\right). \tag{12}
$$
Indeed, a differentiated term, up to its scalar factor, inserts $iB_{x,v}$ just before the corresponding changed link. The ordered prefix and suffix, including the connector and its adjoint, are contractions. At $h=0$ each differs from identity in root mean square by at most $C(1+\log R)\sqrt{R/b}$. Split into straight pieces and apply section 3.1 and (2) to each, telescoping products. A piece traversed backwards is covered by the adjoint estimate. Reuse of the same noise on different pieces requires no independence in this telescoping. The change from zero to $h$ costs at most $C\delta/\sqrt b$ in each product by telescoping the $3R$ rotations. Replace $B_{x,v}$ by $B$ with (9), using the finite basis bound. These comparisons are uniform inside the supremum for each insertion. Sum the errors with their positive scalar weights. The main term is $\mathcal D(iB)=B$ and the weights sum to $(\sqrt b/R^2)R^2(3R)/a=1$. This proves (12).

Since $b\ge R^2$, the right hand side tends to zero. By (10), (12), Markov's inequality and integration in $h$, an event of joint probability at least $1/2$ has (10) and
$$
          \sup_{\|B\|\le3}\|Z(\delta,B)-Z(0)-\delta B\|\le\delta/16.
$$
For a lowest unit eigenvector $v$ of $Z(0)$ use $B=I-3vv^*$. Its norm is $\sqrt6$. Adding $\delta B$ lowers that eigenvalue by $2\delta$ and increases the other two by $\delta$ even at a tie. The middle eigenvalue increases by $\delta$. The norm increases by at least $\delta$ since $-3\lambda_{\min}\ge\|Z(0)\|$ for traceless Hermitian $3$ by $3$ matrices. Indeed the norm is at most $\sqrt6|\lambda_{\min}|$ by the sum constraint. At zero the norm conclusion holds directly. Fix a finite $1/4$-net of this compact set of directions with $M$ elements. For some member both scalar changes are at least $\delta/2$ on the good event. We use fixed-direction changes separately, so there is no variable-direction Jacobian.

## 4.4. Removing the auxiliary noise

For either sign let $g$ be any square integrable original exterior function, measurable off $S$. It stays fixed by every change above. Partition the good event by the first successful net direction. On each part compare $G$ and its image with $g$ by the squared triangle inequality. Under each fixed-direction change the image integral of the squared error is at most twice the full squared error integral by (10), conditional Haar invariance and Gaussian invariance. Summing yields
$$
           \delta^2/8\le (2+4M)\mathbb E |G-g|^2 .
$$
The decomposition of the right hand expectation into $\mathbb E|f-g|^2+\mathbb E\operatorname{Var}_\xi G$, together with (11), therefore gives a fixed $d_0>0$ such that
$$
 d_\pm:=\mathbb E\operatorname{Var}(f_\pm\mid\text{links outside } S)\ge d_0
 \tag{13}
$$
for all sufficiently large $R$ uniformly for $b\ge R^2$. This statement uses exterior conditioning in the original gauge field. The auxiliary noise has been integrated out.

[Full coarse-momentum bound](5-band.md)
