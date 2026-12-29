# Quantitative stability for two qutrits, including a moving kernel

Write $\mathcal T$ for averaging over simultaneous diagonal signs in chosen local bases. This is a Frobenius orthogonal projection. In the corresponding bases for the partial transpose (conjugated on the second factor), the same average commutes with $\Gamma$. Matrices are unnormalized.

**Theorem 2.** Let $Y$ be Hermitian on two qutrits and let $Y^\Gamma\succeq0$. Let $A=\mathcal T(Y)$. If for some $s>0$
$$
 s I\preceq A\preceq \tfrac73s I,\qquad
 \|Y-A\|_F\le 10^{-5}s,
$$
then $Y$ is separable. This holds for arbitrary complex perturbations, arbitrary multiplicities and arbitrary local bases meeting the test. A stronger pointwise test when the sign average has a positive PPT margin is given below.

Scale $s$ to one. Set $W=Y^\Gamma$, $Z=A^\Gamma=\mathcal T(W)$, $\varepsilon=\|W-Z\|_F$, $\mu=\lambda_{\min}(Z)$, $\lambda=\lambda_{\min}(W)$. Then $0\le\lambda\le\mu\le\lambda+\varepsilon$ by averaging and the variational principle.

## 1. Available interior margin

More generally suppose $I\le A\le(1+b)I$ with $0\le b<\sqrt2$. Put
$$
 \delta=\min\{\mu,1-b/\sqrt2\}.
$$
Then $A-\delta I$ is PPT and separable by [Theorem 1](sign.md), since $b\le\sqrt2(1-\delta)$. If $\delta=1$ then $A=I$, which gives the same conclusion directly. As $Y-A$ has trace zero, the [scaled ball](path.md) proves separability of $Y$ whenever $\varepsilon\le3\delta/\sqrt8$. At $b=4/3$ this settles Theorem 2 for $\mu\ge1/1000$.

## 2. Local alignment of the small eigenvalue

Assume $\mu<1/1000$. In the sign form of $Z$ every two-coordinate principal subblock of the central block and every outer pair has smallest eigenvalue at least $1-2/3=1/3$ by the bound $2/3$ on off-diagonals inherited from $A$. Interlacing implies that only one eigenvalue can be below this value. Its unit eigenvector $x$ lies on the diagonal rays. Make its coordinates $x_i$ nonnegative by a local diagonal unitary, which commutes with the signs. Write $g=1/3-\mu>0.332$. Deleting coordinate $i$ in the central eigenvalue equation gives
$$
 g\sqrt{1-x_i^2}\ \le \sqrt{8/9}\,x_i.
$$
Therefore $x_i^2>1/10$ for each $i$.

Choose a unit eigenvector $w$ of $W$ at $\lambda$, with $x^*w\ge0$. Projecting $(Z-\lambda I)w=(Z-W)w$ onto $x^\perp$ gives
$$
 \|(I-xx^*)w\|\le \varepsilon/g,\qquad
 \|w-x\|\le\sqrt2\,\varepsilon/g.
$$
Use row vectorization, $D=\mathrm{diag}(x_1,x_2,x_3)$, and write $\mathrm{mat}$ for its inverse vectorization map. Define
$$
 H=I+\mathrm{mat}(w-x)D^{-1},\quad U=H\otimes I,\quad F=\sqrt D\otimes\sqrt D .
$$
Thus $Ux=w$ and $\|H-I\|_{\rm op}\le\sqrt{20}\varepsilon/g<1$, so both local filters are invertible. With $e=\mathrm{vec}(I)/\sqrt3$, $K=I-ee^*$, one has $Fe=x/\sqrt3$. Hence
$$
 E=F[U^*(W-\lambda I)U-(Z-\mu I)]F=KEK .
$$
Writing $J=(U-I)F$, we have
$$
 \|J\|_F\le \|w-x\|\,(\min x_i)^{-1/2}\sqrt{\operatorname{Tr} D}
 \le \sqrt{2\sqrt{30}}\,\varepsilon/g\le 10\varepsilon .
$$
Indeed $J=\mathrm{mat}(w-x)D^{-1/2}\otimes\sqrt D$ and $\operatorname{Tr}D\le\sqrt3$. By the maximum row sum on $Z$ and positivity of $W-\lambda I$,
$\|W-\lambda I\|_{\rm op}\le 11/3+\varepsilon<3.7$. Expanding $UF=F+J$ and using $\|F\|_{\rm op}\le1$ gives
$$
 \|E\|_F\le4\varepsilon+3.7(20\varepsilon+100\varepsilon^2)
 \le79\varepsilon.
$$
Here the unfiltered error is bounded by $\|W-Z\|_F+3|\lambda-\mu|$.

## 3. A separable reserve on that face

Set $c=3/1250$, $R=c F^{-1}K F^{-1}$. Then $R$ is sign invariant, $Rx=0$ and $\|R\|_{\rm op}\le10c$. Thus $Z-\mu I-R\succeq0$ by the gap. Also
$$
 0\le R^\Gamma\le \frac{4c}{3\min_i x_i^2}I\le0.032 I .
$$
Indeed $K^\Gamma=I-\mathrm{Swap}/3$ and the filters are real diagonal. Consequently $A-\mu I-R^\Gamma$ is PPT with spectrum between $0.967$ and $7/3$. The ratio is below $1+\sqrt2$. It is separable by Theorem 1, so $Z-\mu I-R$ and its local filtering by $F$ are separable.

We use the [prior face lemma, §2](../face/boundary.md), [rechecked by a matrix polynomial](review/face.md). On this prescribed face, $K+L$ is separable for $L=KLK=L^*$ and $\|L\|_F\le7/20$. Our constants give $79\varepsilon\le0.00079<0.00084=7c/20$. Thus the second term below is also separable:
$$
 FU^*(W-\lambda I)UF =
 F(Z-\mu I-R)F + (cK+E).
$$
Undo the two filters, add the separable $\lambda I$, and partially transpose. This proves Theorem 2. When $w=x$, the alignment term vanishes, $\lambda=\mu$ and $\|E\|_F\le\varepsilon$. In that case the radius $0.00084$ suffices in both branches.

## 4. Larger bounds for the four-high, five-low spectrum

At $t=(1+\sqrt{17})/4$, let $Y=I+tP$ with an arbitrary rank-four orthogonal projector on two qutrits. It is APPT by the [ordered-eigenvalue proof in issue 430](https://github.com/OpenRSI-Foundation/physics-commons/issues/430). In particular $I\le A\le(1+t)I$. The [earlier spectral test](../face/spectral.md) proves separability when $\lambda\le \kappa=17/5000$. Otherwise $\mu\ge\lambda>\kappa$, so Section 1 shows that
$$
 \|P-\mathcal T(P)\|_F \le \frac{3\kappa}{\sqrt8\,t}=0.00281567\ldots
$$
suffices in all cases. This measures the entire discarded part, without requiring the average to be a projector. When $\mu\ge 1-t/\sqrt2$, Section 1 alone allows $3(1/t-1/\sqrt2)/\sqrt8=0.07813843\ldots$.

Even if the spectrum changes, for any sign-invariant rank-four projector $Q$,
$$
 Y^\Gamma\succeq0,\qquad \|Y-(I+tQ)\|_F\le z=7/4000
 \quad\Longrightarrow\quad Y\text{ is separable}.
$$
Indeed the sorted spectral error is at most $z$ by Hoffman–Wielandt and $\|Y-A\|_F\le z$ by projection. The prior spectral test covers $\lambda\le\kappa-z$. Otherwise set $\delta=\kappa-z$. The sign operator $A-\delta I$ is PPT, with eigenvalues between $1-z-\delta$ and $1+t+z-\delta$, a ratio below $1+\sqrt2$. Apply Theorem 1 and the scaled ball, since $8(35)^2=9800<9801=9(33)^2$.

These are sufficient conditions in a specified orientation. To deduce absolute separability of a spectrum by these tests, every orientation would have to be covered.
