# Smooth ambient rigidity on the regular rotating Nariai branch

Denis Titov, with derivation and calculations assisted by OpenAI Codex (GPT-6).

**Claim for review.** In Theorem 6.8 of Ye Zhou, the same local classification holds for every $0\le z=a^2/r_0^2<2\sqrt3-3$ on the regular cosmological double-root branch. The assumptions are a smooth four-dimensional vacuum metric satisfying $\mathrm{Ric}(g)=\Lambda g$, $\Lambda>0$, a degenerate Killing horizon with a compact marked $S^2$ section and a nonzero normalized generator, and the prescribed intrinsic rotating Nariai horizon data. On a two-sided neighborhood of the section the metric is locally Kerr–de Sitter or rotating Nariai, with the reference fixed by the normalized first transverse trace as in Zhou. In particular, it has an axial Killing field commuting with the horizon generator. For $z>0$ this extends the intrinsic rotational action, up to the same marking. The more general question about arbitrary horizon data, matter or higher dimensions remains open. [Zhou, §6, particularly Proposition 6.3 and Theorem 6.8](https://arxiv.org/html/2611.11495v1#S6)

## A weighted estimate for all transverse orders

Use the sectional metric $\gamma$, its area measure, the horizon one-form $h$, and $F$ in Zhou's stationary Gaussian-null convention. Write $\Gamma>0$ for the horizon function, set $f=-\log(\Gamma/\Gamma_0)$ for a positive constant $\Gamma_0$, and set $g=df$, $a_0=h-g$, $W=|g|^2$. The one-form $g$ is meridional, whereas $a_0^\sharp$ is a latitude-dependent multiple of the axial Killing field. Thus $g\perp a_0$ and $\operatorname{div}a_0=0$. The explicit horizon data give

$$F=\Gamma^{-1}+|a_0|^2,\qquad F-|h|^2=\Gamma^{-1}-W,\qquad
4K=4\Lambda+|h|^2-2\operatorname{div}h.$$

The last identity is the trace of the vacuum horizon equation. Indices and real tensor norms below use $\gamma$. For a covariant derivative array $X_{i,ab}$ of symmetric tracefree two-tensors, define

$$\mathcal B_h(X)_{ab}=-h^c(X_{a,bc}+X_{b,ac})+h_a X^c{}_{,bc}+h_b X^c{}_{,ac}.$$

Here $X^c{}_{,bc}=\gamma^{cj}X_{j,bc}$. The two algebraic identities needed below are

$$|\mathcal B_h(X)|\le 2|h||X|,\qquad
\langle\mathcal B_h(v\otimes k),k\rangle=0.$$

The first is Zhou's two-dimensional estimate. In an orthonormal frame put $h=(p_1,p_2)$ and write each $X_{j}$ by its two real entries $(u_j,v_j)$, with diagonal entries $u_j,-u_j$. The two entries of $\mathcal B_h(X)$ are $2(p_1v_2-p_2v_1)$ and $2(p_2u_1-p_1u_2)$. Cauchy–Schwarz gives the norm bound. Substituting $X_j=v_j^{\,\mathrm{form}}k$ gives the second identity by cancellation. These facts apply pointwise to arbitrary derivative arrays.

Fix an integer $n\ge1$, put $p=n+\tfrac12$ and conjugate Zhou's transverse operator by the positive smooth scalar $e^{pf}$, defining $L_n=e^{-pf}\mathcal P_n e^{pf}$. Its transport term is $2p(h-g)^\sharp\cdot\nabla$ and has zero real integrated pairing on the closed section. The conjugation of the rough Laplacian contributes $-p\operatorname{div}g-p^2W$ to the potential. The old transport contributes $2p^2\langle h,g\rangle=2p^2W$. The conjugated $\mathcal B_h$ has the same real pairing by the second algebraic identity, and the $dh$ term in Zhou's (6.12) has zero pairing. In two dimensions the curvature part of the Lichnerowicz operator on these tensors is $4K$. Therefore for every smooth real tracefree $k$,

$$
\langle L_n k,k\rangle
=\int_S\bigg[|\nabla k|^2+\langle\mathcal B_h(\nabla k),k\rangle
+\Big(2\Lambda+|h|^2-\tfrac52\operatorname{div}g
          +\frac{n(n+1)}{\Gamma}+\tfrac14 W\Big)|k|^2\bigg].
$$

In particular the coefficient of the divergence uses $n-p=-1/2$ from (6.12) and another $-2$ from $4K$. The positive $W/4$ uses $p^2-n(n+1)=1/4$.

Set $X=\nabla k+\tfrac52 g\otimes k$. On the closed section,

$$\int_S |X|^2=\int_S \left[|\nabla k|^2+
       \left(-\tfrac52\operatorname{div}g+\tfrac{25}{4}W\right)|k|^2\right].$$

The real pairing of $\mathcal B_h(X)$ equals that of $\mathcal B_h(\nabla k)$. The algebraic norm bound gives $|X|^2+\langle\mathcal B_h(X),k\rangle+|h|^2|k|^2\ge (|X|-|h||k|)^2\ge0$. Combining the preceding identities yields the estimate

$$
\langle L_n k,k\rangle\ \ge\ \int_S
    \left(2\Lambda+\frac{n(n+1)}{\Gamma}-6|d\log\Gamma|^2\right)|k|^2 .
$$

## Uniform positivity and local isometry

With $w=\cos^2\theta$, write $y=\Lambda r_0^2=3(1-z)/(3+z)$ and $d=z(1-z)/(3+z)$. On the regular branch $y-z=(3-6z-z^2)/(3+z)>0$ and $0\le d\le z$. The meridional part of the exact horizon one-form gives

$$
\frac{W}{\Lambda}=\frac{4z^2}{y}
 \frac{w(1-w)(1+dw)}{(1+zw)^3}
 \le 4z\,\frac{w(1-w)}{(1+zw)^2}
 \le \frac{z}{1+z}.
$$

The last step is the square identity $(1+zw)^2-4(1+z)w(1-w)=(1-(2+z)w)^2$. Because $z<2\sqrt3-3<1/2$, the potential is bounded below by $2\Lambda(1-2z)/(1+z)>0$ for every $n$. Even its infimum over the whole branch is at least $(3\sqrt3-5)\Lambda/2$. Thus $L_n$ and its smoothly conjugate $\mathcal P_n$ have zero kernel. Real and imaginary parts give the same conclusion for complexified tensors.

For each fixed $z$ the normalized cut and the comparison family in Zhou's Lemmas 6.6–6.7 exist on the regular branch. Matching the normalized first trace fixes the family member. Proposition 6.3 and the injectivity just proved identify the first transverse tensor. At subsequent orders the first differing section tensor is tracefree and lies in $\ker\mathcal P_n$, and the two remaining coefficients are algebraically fixed. Induction therefore matches all marked transverse jets. Zhou's spacelike graph condition holds because $F-|h+d\log\Gamma|^2=\Gamma^{-1}>0$ throughout the branch. Applying his smooth continuation theorem as in Theorem 6.8 gives the two-sided local isometry and the commuting rotation. The degenerate endpoint $3-6z-z^2=0$ is outside this argument. [Zhou, theorem and reconstruction](https://arxiv.org/html/2611.11495v1#S6)

The rotation preserves the normalized cut and induces the original axial action on the sphere of horizon generators. In coordinates based on an arbitrary initial cut, its lift can acquire a component along the generator. The isometry retains this cut as a graph, as specified in Zhou's marked formulation.

The exact script recalculates $4K$, $\operatorname{div}g$ and $W$ from the diagonal section metric in $x=\cos\theta$ coordinates, expands the tensor map componentwise, and checks the energy and latitude identities. The official numerical benchmark separately certifies an interval for Zhou's original criterion with spatial extrema. [Symbolic verification](verify.py) · [Independent weak-form check](check_pairing.py) · [Official benchmark verdict](check_output.txt)
