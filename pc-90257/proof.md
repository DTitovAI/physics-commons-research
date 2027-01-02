# Which two groups can split into an attracting quaternionic lock?

Denis Titov (DTitovAI) · [PC-90257](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90257) · Partial result

## 1. Statement

Use the complete graph, freely chosen real frequencies of sum zero, and **strict** linear attraction after removing exactly the translations and imaginary rotations, as in the [question](https://github.com/OpenRSI-Foundation/physics-commons/issues/2514). For a partition into nonempty groups of sizes $m\le n$, put $N=m+n$. Its width is the larger within-group diameter, using circular distance in the real phase plus Euclidean distance in the imaginary position. A singleton has diameter zero.

**Theorem.** Strictly attracting non-real equilibria of arbitrarily small width exist exactly for
$$
 (m\ge2,\ n>2m)\quad\text{or}\quad(m\ge3,\ n=2m).
$$
In the positive cases any prescribed distance $d>0$ between the two group means in imaginary space works. The examples can have all states distinct. In the negative cases there is a strictly positive excluded width depending only on the sizes. There is **no** bound on intergroup distance or frequencies in this exclusion, and no collinearity hypothesis.

In particular the minimum number admitting attraction at arbitrarily small two-group width is seven. For four, five or six oscillators any attracting example must stay a positive distance from every such split, even as imaginary separations escape to infinity. This does not settle existence away from those neighborhoods. The unrestricted bounds remain $4\le N_{\min}\le7$.

Zhang and Cui [1,2] already give the upper bound, the three-distinct-state comparison, the transverse test and exclusions including four-site paired frequencies. Ma [3] rules out a zero frequency at four. We address an unrestricted number of distinct states near two groups. The borderline $2+4$ needs fourth order. The first favorable equality case $3+6$ is decided by skewness.

## 2. Reduction without a planar hypothesis

Write $c_{ij}=\cos(w_j-w_i)$, $d_{ij}=|v_j-v_i|$, $h(x)=\sinh(x)/x$ with $h(0)=1$. Equilibrium of the imaginary coordinates means
$$
 \sum_{j\ne i} c_{ij}h(d_{ij})(v_j-v_i)=0 .
$$
The real equations assign the frequencies uniquely by negating the real coupling forces, with zero sum by antisymmetry. Let $B$ be the Laplacian of the displayed weights, with negative off-diagonal sign. Its kernel contains the constant vector and the coordinate columns of the positions. For collinear positions $v_i=s_i e$, write $z_i=w_i+\mathrm i s_i$. Direct differentiation gives the negative Jacobian as the realification of the complex Laplacian $L$ with weights $\cos(z_j-z_i)$ and two copies of $B$ [2, §1]. At a non-real collinear equilibrium the removed directions are complex translation and, in each transverse block, the constant and height vectors. Thus a necessary test is strict positive real parts for $L$ on the translation quotient. It suffices together with positivity of $B$ off the two kernel vectors.

Take a hypothetical attracting sequence of widths $\delta\to0$. We take subsequences throughout. If the imaginary mean distance stays bounded, pass to a limit after translating. A nonzero limit forces the limiting cross cosine to vanish by equilibrium. At zero limiting distance the negative Jacobian tends to four copies of the real phase Laplacian. A negative limiting cross cosine would give a negative eigenvalue $N c_{\rm cross}$, impossible by continuity since symmetry directions have eigenvalue zero. A positive one would give $\operatorname{rank} B=N-1$ nearby, impossible for a non-real equilibrium. Thus in this case too the cross cosine tends to zero.

Suppose the distance $d$ diverges. Project each imaginary equation onto the unit vector between the means. Intraclass terms are $O(\delta)$. Each cross term is, up to a common sign in each equation,
$$
 \sinh d\, [1+O(\delta)]\cos(w_j-w_i),
$$
uniformly, by the distance and direction estimates $d_{ij}=d+O(\delta)$ and $|\widehat{v_j-v_i}\cdot e|=1+O(\delta/d)$. Averaging the cross cosines first at one site gives limiting mean phase gap $\pm\pi/2$. Use lifts within each group, and reflect the phases (and frequencies) if necessary so the gap is $\pi/2+\theta$. With centered real deviations $x_i$, the cross angles from the first group are $\pi/2+\theta+x_j-x_i$. Let $M=|\theta|+\max_i|x_i|$. Expanding the projected equations at every site in both groups, their centered averages give
$$
  \theta-x_i=O(\delta/\sinh d+\delta M+M^3)\quad(i\in A),
  \qquad
  \theta+x_j=O(\delta/\sinh d+\delta M+M^3)\quad(j\in B_{\rm group}).
$$
Averaging then subtracting yields $M=O(\delta/\sinh d)$. Consequently even the cross entries of $B$ tend to zero.

In all cases $B$ tends to the direct sum of two complete unit Laplacians. For sufficiently small width its rank is at least $N-2$. The kernel condition now forces collinearity. Fix the height axis so the second group has greater mean. The nonzero difference of the means is denoted $d$. To justify this also near zero, a centered height vector is in the kernel. If both group averages vanish, positivity on the within-group centered subspace forces the vector to vanish. More precisely, when $d\to0$, the centered height deviation inside the groups is $o(d)$: apply the within-group projection to the kernel equation after subtracting the common mean. The within-group block has bounded inverse and the cross block to group constants is $o(1)$. We may reflect phases in the bounded case as well.

## 3. Coordinates uniform in the gap

Put $u=\operatorname{sech}d,\ t=\tanh d$. Write the centered real and imaginary deviations within the two groups as $u y_i$ and $t b_i$, and the phase gap as $\pi/2+u\Theta$. All $y,b,\Theta$ tend to zero by §2. Use $A,B_{\rm group}$ for the two groups. Divide the imaginary equations by $t$. Internal forces now use
$\cos(u\Delta y)\sinh(t\Delta b)/t$.
A cross force from first to second is
$$
 -\frac{\sin(u(\Theta+y_j-y_i))}{u}
 \left(\cosh(t(b_j-b_i))+\frac{\sinh(t(b_j-b_i))}{t}\right).
$$
Reverse the sign for the opposite force. These expressions extend analytically to the closed quarter circle $u^2+t^2=1$, including both endpoints. Solve the centered equations in each group and the first group's mean equation. At zero, the derivative with respect to $(b_A,b_B,\Theta)$ is $(-mI,-nI,-n)$ in those components. Thus there is a uniform analytic chart by the implicit function theorem and compactness. It contains every sequence in §2 eventually and gives actual equilibria for interior parameters. To first order
$$
 b_A=(n/m)y_A,\qquad b_B=(m/n)y_B,\qquad \Theta=0.
$$

On the complex translation quotient at zero width, $uL$ has the simple eigenvalue $-\mathrm i Nt$ and the remaining eigenvalues $mu-\mathrm i nt$, $nu-\mathrm i mt$ of multiplicities $m-1,n-1$. The separation is uniform up to the endpoints. The entries of $uL$ are analytic there. Denote the simple branch by $\ell$, and for $u,t>0$ set
$$
 \lambda=\ell/u,\qquad K=\frac{\operatorname{Re}\lambda}{N t^2}.
$$
This real function extends analytically in local coordinates across both endpoints. Indeed at $u=0$ the scaled matrix is purely imaginary times a real symmetric matrix, so $\operatorname{Re}\ell$ is divisible by $u$. At $t=0$ the divided equations say that the height vector scaled by $1/t$, with limiting mean difference one, is a nonconstant kernel vector of the real Laplacian. Thus $\ell=0$ there. The divided equations are even in $t$ and $uL$ is conjugated upon reversing $t$, giving the factor $t^2$. In particular all Taylor estimates in $y$ below are uniform. At each **fixed** positive $d$, the other quotient eigenvalues and both transverse blocks off their kernels remain strictly stable for sufficiently small width. Hence the sign of $K$ alone then decides strict attraction, with zero insufficient.

## 4. The sign calculation

Use $r=n/m$, $H=\sinh d$, $C=\cosh d$, $c=-\mathrm i H$. Denote group averages by angle brackets. First split only the smaller group. In this section $x_i=u y_i$, and its complex deviations are $\zeta_i$, of mean zero. By permutation symmetry the larger group is unsplit. Put $\phi=\pi/2+\mathrm i d+\theta$ for the complex mean difference. Imaginary stationarity is
$$
 \operatorname{Im}\langle\sin(\phi-\zeta)\rangle=0,\qquad
 \operatorname{Im}\left(\sum_{j\in A}\sin(\zeta_i-\zeta_j)
                 -n\sin(\phi-\zeta_i)\right)=0.
$$
The centered second equation gives, with $z=1+\mathrm i rH$,
$$
 \zeta_i=z x_i+\mathrm i\beta(x_i^2-\langle x^2\rangle)+O(|x|^3),
 \qquad \beta=-r^2 C H.
$$
Indeed the linear term sets $\operatorname{Im}\zeta_i=rH x_i$ to first order, and the centered second-order forcing is $(n C/2)\operatorname{Im}z^2$ times the centered squares. The mean equation gives
$$
 \theta=-\frac{C}{2H}\operatorname{Im}\langle\zeta^2\rangle
             -\frac16\operatorname{Re}\langle\zeta^3\rangle+O(|x|^4).
$$
For $g_i=\cos(\phi-\zeta_i)$ this yields
$\operatorname{Re}\langle g\rangle=
\operatorname{Im}\langle\zeta^2\rangle/(2H)+O(|x|^4)$.

In an orthonormal real basis with the normalized group contrast first, the first diagonal entry of the quotient is $N\langle g\rangle$. The column coupling it to the centered first group is
$\sqrt{nN/m}(g-\langle g\rangle)$, choosing the contrast positive there. The other group is decoupled. The first-group internal block is $(m+nc)I+n C\Pi\operatorname{diag}(\zeta)\Pi+O(|x|^2)$ on the centered space with projection $\Pi$. This follows directly from the cross edges and the absence of linear terms in the internal cosines. Use transpose, not conjugate transpose, in the Schur complement of this complex symmetric matrix. The eigenvalue shift starts at second order. Expanding the inverse at $Nc$ with gap $m(c-1)$ gives
$$
 \frac{\lambda}{N}=\langle g\rangle+
 \frac{r}{c-1}\big(C^2\langle\zeta^2\rangle-Cc\langle\zeta^3\rangle\big)
 +\frac{r^2 C^3}{(c-1)^2}\langle\zeta^3\rangle+O(|x|^4).
$$
Consequently the coefficient of $\langle x^2\rangle$ in $\operatorname{Re}(\lambda/N)$ is
$r+\operatorname{Re}(r C^2 z^2/(c-1))=r^2(r-2)H^2$.
The cubic coefficient at $r=2$ is
$$
 \frac{\beta}{H}+\operatorname{Re}\left[
 \frac{r(2 C^2\mathrm i\beta z-C c z^3)}{c-1}
 +\frac{r^2 C^3 z^3}{(c-1)^2}\right]_{r=2}
 =-\frac{2H^2(12H^2+7)}{C},
$$
where $\beta$ is also evaluated at $r=2$.

Rescaling and using independent permutations of the centered variables in the two groups, the full quadratic part of $K$ is
$$
 r^2(r-2)\langle y_A^2\rangle + r^{-2}(r^{-1}-2)\langle y_B^2\rangle .
 \tag{1}
$$
Indeed no bilinear invariant between the two centered spaces exists, and exchanging groups and reversing the phase and height signs gives the reverse calculation. For $r=2$ the pure first-group cubic in $K$ is
$$
 -2(12t^2+7u^2)\langle y_A^3\rangle .                       \tag{2}
$$

### The zero cubic at $2+4$

For two first-group members write their deviations as $\pm\zeta$ with real parts $\pm x$. The stationary equations become
$$
 \operatorname{Im}(\sin\phi\cos\zeta)=0,\qquad
 \operatorname{Im}(\sin\zeta(\cos\zeta+2\cos\phi))=0.
$$
Matching coefficients, using the exchange symmetry, gives
$$
 \zeta=(1+2\mathrm iH)x-\mathrm iH(28H^2+13)x^3/3+O(x^5),
 \qquad
 \theta=C\big[-2x^2+(36H^2+11)x^4/3\big]+O(x^6).
$$
Put $g=\cos\phi\cos\zeta,\ f=\sin\phi\sin\zeta$. The two-dimensional block in the preceding calculation gives exactly
$$
 (\lambda-6g)(\lambda-2\cos(2\zeta)-4g)=24 f^2.
$$
For reproducibility, use subscripts for power coefficients in $x$, $a=6g$, $b=2\cos(2\zeta)+4g$, $\Delta=2(c-1)$. Then
$$
 \lambda_2=a_2+24 f_1^2/\Delta,\qquad
 \lambda_4=a_4+48 f_1 f_3/\Delta
                    -24 f_1^2(\lambda_2-b_2)/\Delta^2 .
$$
Substitution gives $\operatorname{Re}\lambda_2=0$ and
$\operatorname{Re}\lambda_4=-12H^2(1+4H^2)(13+20H^2)/(1+H^2)$.
Thus, for $y_A=(v,-v)$,
$$
 K(y_A,0)=-2(u^2+4t^2)(13u^2+20t^2)v^4+O(v^6).                \tag{3}
$$
These identities can also be checked by [symbolic substitution](check.py). Computations at fixed $0<d<\infty$ determine the Taylor coefficients, and §3 justifies taking uniform remainders **after** rescaling.

## 5. Conclusion and scope

If $n<2m$, (1) is negative definite on the available deviations. If $m=1$ the first term is absent and the second is strictly negative whenever there is a split. Zero deviations leave a purely imaginary quotient mode. For $2+4$ the Hessian in the second group is uniformly negative near zero by (1) and compactness. At any fixed small first split the first derivative in the second group at zero is zero by permutation symmetry. Thus $K(y_A,y_B)\le K(y_A,0)-c_0\|y_B\|^2$ for a fixed $c_0>0$, and (3) finishes this case. This proves the uniform exclusions by the sequence argument of §2.

When $m\ge2,\ n>2m$, split only the first group along any nonzero centered vector. For $n=2m,\ m\ge3$ take a small positive multiple of $(-2,1,1,0,\ldots,0)$ in the first group. Equations (1) and (2), respectively, give $K>0$ for sufficiently small positive amplitudes at every fixed $d>0$. Section 3 supplies genuine equilibria, including transverse stability. By openness in the chart we can perturb the two centered vectors to have distinct entries within each group. The separated group means keep the groups distinct. The frequencies are chosen anew for these equilibria as permitted by the problem.

This classifies accumulation at two groups, including mixed splittings and unbounded mean separation in the exclusion. No claim of a global obstruction at sizes four through six follows from it.

## References

1. X. Zhang and Z. Cui, [problem and three-state result](https://github.com/OpenRSI-Foundation/physics-commons/issues/2514), [fixed materials](https://github.com/DelicateNorman/pc-open-questions-20261216/tree/19becc013aa67d973a20ff710e4da7d4505dde44/locks).
2. X. Zhang and Z. Cui, [#2611](https://github.com/OpenRSI-Foundation/physics-commons/issues/2611), [full transverse test](https://github.com/DelicateNorman/pc-90257/blob/fcb468cdc88a5d5072ba13a38f8c987787fae117/submission/proof.md). We use the elementary blocks directly.
3. Y. Ma, [#12393](https://github.com/OpenRSI-Foundation/physics-commons/issues/12393), [zero-frequency exclusion](https://github.com/yuema137/physics-commons-tasks/blob/293a93efcc57781b3f8fb4be66e91ad62b59cc9b/results/pc-090257-zero-frequency/zero-frequency.md).
4. T.-Y. Hsiao, Y.-F. Lo and W. Wang, [Synchronization in the quaternionic Kuramoto model](https://arxiv.org/abs/2309.01893). M. Thümler et al., [Synchrony for weak coupling in the complexified Kuramoto model](https://arxiv.org/abs/2404.19637).
