# A test with no local basis search

Denis Titov · Independent researcher · Problem 70 · Partial result

We give a second application of the fixed-face estimate in [Theorem 1](boundary.md). This part is independent of the two-row construction of [Theorem 2](band.md). In particular the small width of its Schmidt-rank-two band is unrelated to the threshold in this test.

Let $t=(1+\sqrt{17})/4$, $q=(\sqrt{17}-3)/2$ as before. For a Hermitian matrix $Y$ on two qutrits write $y_1\ge\cdots\ge y_9$ for its eigenvalues and set
$$
 d=\left(\sum_{j=1}^4(y_j-1-t)^2+\sum_{j=5}^9(y_j-1)^2\right)^{1/2},
 \qquad \lambda=\lambda_{\min}(Y^\Gamma),\quad \kappa=17/5000.
$$

**Theorem 3.** If $\lambda\ge0$ and $d+\lambda\le\kappa$, then $Y$ is separable.

For a trace-one state $\rho$ use $Y=(9+4t)\rho$. Equivalently in trace-one units, require $\lambda_{\min}(\rho^\Gamma)\ge0$ and the sum of this minimum and the Euclidean distance to the four high and five low target eigenvalues to be at most $17/(5000(9+4t))$. The distance is computed on the sorted eigenvalues. In particular a counterexample at the target spectrum must have strictly positive minimum after partial transpose, above this number. This is a sufficient test in one orientation. Applying it to a different orientation requires recalculating the minimum.

## 1. Orient by the actual minimum

Choose a rank-four projector $P$ onto four leading eigendirections, so $Y=I+tP+Z$ with $\|Z\|_F=d$. Choose a unit eigenvector of $Y^\Gamma$ at $\lambda$ and take its Schmidt bases, conjugating the second basis for $Y$. The eigenvector now has coordinates
$$
 z=|D\rangle/\sqrt{A},\qquad D=\operatorname{diag}(l),\quad l=(1,s,r),\qquad 0\le r\le s\le1,\qquad A=1+s^2+r^2 .
$$
Use $P_0$ of Theorem 1 in these bases. For swap $F_0$, the matrix $W=(D\otimes D)F_0$ is $A$ times the partial transpose of $|z\rangle\langle z|$. Its four lowest eigenvalues are $-s,-r,-sr,r^2$ up to order, with $P_0$ a minimizing projection even at ties. The gap above them is $r(s-r)$. If $\delta=\|P-P_0\|_F$, the weight transferred across the gap is $\delta^2/2$. Using $\|Z^\Gamma\|_{\rm op}\le d$ gives
$$
 \kappa A\ \ge\ (\lambda+d)A \ \ge\
 D_*+\tfrac t2 r(s-r)\delta^2,\qquad
 D_*=A-t(s+r+sr-r^2).                                                   \tag{8}
$$
In particular
$$
 D_*=\tfrac{2+t}{4}(1-s)^2+(1+t)(r-q(1+s)/2)^2\le3\kappa.
$$
Thus $s>0.88$ and $0.45<r<0.65$, since $|r-q(1+s)/2|<0.07$. This also proves invertibility of the new filter before it is used.

## 2. Move the reference to the kernel face

Let $B=\sqrt D\otimes\sqrt D$, $e=|I_3\rangle/\sqrt3$, $K=I-ee^*$, and
$$
 M=B(Y^\Gamma-\lambda I)B,\qquad X_l(\lambda)=K B (R(P_0)^\Gamma-\lambda I) B K .
$$
Since $Be$ is proportional to $z$, $M=KMK$. Subtracting the same minimum in both terms gives
$$
 \|M-X_l(\lambda)\|_F\le t\delta+d .                                     \tag{9}
$$
The cost of the subtraction will enter through the available face radius. A direct charge of $\lambda$ for the full Frobenius norm of $\lambda B^2$ would be unjustified.

Write $J=I_3-\mathbf1\mathbf1^\top/3$. The diagonal-vector block on the rays $ii$ of $X_l(0)$ is
$$
 V=J\left(\operatorname{diag}\big((1+t/2)l_i^2+t\,r^2\mathbf1_{i=3}\big)
                  -(t/2)ll^\top\right)J.
$$
Use column-vector convention for $l$. The remaining rays $ij$, $i\ne j$, carry $p_{ij}=(1+t/2)l_i l_j$. Let $c$ be the minimum of six numbers, two per unordered pair,
$$
 c_{ij}^{(1)}=-3V_{ij},\qquad c_{ij}^{(2)}=\tfrac32(p_{ij}+V_{ij}).
$$
These are the constraints for the same fourth-root product decomposition as in Theorem 1. Indeed the weight of a pair in $X_l(0)-cK$ is $-V_{ij}-c/3$ and each of the two remaining populations $p_{ij}-c$ must dominate that weight. The block on the rays $ii$ has zero row sums, fixing its diagonal.

At $\lambda\ge0$ the block is $V-\lambda J D^2 J$ and the other populations are $p_{ij}-\lambda l_i l_j$. Each entry of $J D^2 J$ has absolute value at most $2/3$, by the column norms of $J$. Thus the first cap loses at most $2\lambda$ and the second at most $5\lambda/2$. Hence $X_l(\lambda)-(c-5\lambda/2)K$ is separable whenever $c-5\lambda/2\ge0$.

## 3. Scalar verification

On $0.88\le s\le1$, $0.45\le r\le0.65$ every one of the six caps $c_j$ satisfies
$$
 g_j=\tfrac7{20}c_j-\kappa>0,\qquad
 F_j=2t(D_*-\kappa A)+g_j^2 r(s-r)>0 .                                  \tag{10}
$$
Here is a finite certificate for (10). In [edge.py](edge.py) using [slack.py](slack.py), set $\omega=2t$ and reduce $\omega^2=\omega+4$. The array H is four times the block before projection by $J$. Left and right multiplication by $3J$ yields $36V$. Hence the two integer polynomial expressions for $72c_j$ are $-6(36V_{ij})$ and $3[9(4+\omega)l_i l_j+36 V_{ij}]$. The tested polynomials are $180000g_j=875(72c_j)-612$ and $180000^2 F_j$. Affinely pull the rectangle back to the unit square, clearing positive denominators. Convert both variables to the Bernstein basis as in Theorem 2. If a coefficient is not strictly positive, bisect both intervals and check **all four** children. Exact arithmetic finishes at depth at most three. The 1,440 leaf coefficients are positive. The certificate uses a finite covering of the closed rectangle, with no sampling assumption.

Take the minimizing cap in (10). Equation (8) now yields $t\delta<7c/20-\kappa$. Thus
$$
 t\delta+d<7c/20-\lambda\le \tfrac7{20}(c-5\lambda/2).
$$
In particular $c-5\lambda/2>0$. By (9) and the fixed-face estimate in Theorem 1, $M$ is separable. Undo the local filter, restore $\lambda I$, and transpose back. This proves Theorem 3.

For $Y=I+tP$, writing $\eta_3(P)=\max(0,-\lambda_{\min}(P^\Gamma))$, the test implies separability for $\eta_3(P)\ge(1-\kappa)/t$. Equivalently a putative entangled example has to stay a positive distance from the singular partial-transpose boundary, in every local basis. This conclusion and the test using Schmidt rank at most two have different hypotheses.
