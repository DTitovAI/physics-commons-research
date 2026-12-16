# Thermal fluctuations across independent Gibbs-state draws at a common label

This is the conditioning step in [the main proof](proof.md). Work with the joint disorder and metastate law there. A shape $X$ includes any one representative of a translation class. Put $s_x=\sigma_{x+X}$ in this note. For a centred cube $B$ of $n$ translates use the feature vector $z=(s_x)_{x\in B}/\sqrt n$. Write $z_\Gamma=\Gamma z$, $V_\Gamma={\rm Cov}_\Gamma z$. Norms of features are one and ${\rm tr}\,V_\Gamma\le1$.

We use two choices of information $S$ carried by a sampled pair $(J,\Gamma)$.

* Initially $S=J$.
* Later $S$ includes $J$ and the row of the total Gibbs overlap kernel, defined below.

Let $K_S$ be the conditional law of $\Gamma$ and $\overline V_S=\int V_\Gamma K_S(d\Gamma)$. The goal for both choices is
$$
             \mathbb E\,{\rm tr}(\overline V_S^2)\longrightarrow0. \tag{F1}
$$
The square is of an average over independent Gibbs draws. Exchanging the square and that average is prohibited here.

## 1. Noise lemma

For independent standard normal variables $G_x$ put $H=G\cdot z$, $h=tH$, $0<t\le1$. Add $tG_x/(\beta\sqrt n)$ to each coupling at $x+X$, writing $J'$ for the new disorder and $\Gamma'=\Gamma^h=e^h\Gamma/\Gamma(e^h)$. For fixed field this is a finite coupling change. Let $S'$ be the same information at the new pair.

We use two properties, proved separately below.

1. For each fixed finite shift the information is transported bijectively modulo null sets, and $K_{S'}$ is the pushforward of $K_S$ by the Gibbs tilt.
2. For every fixed bounded measurable function $F$ of that information, with variance over $G$ at fixed $(J,\Gamma)$,
$$
                 \mathbb E\,{\rm Var}_G F(S')\longrightarrow0         \tag{F2}
$$
as $B$ grows at each fixed $t$. It suffices to use a measurable version of the primed observable on the shifted pair.

Take $F(S)=\int\Gamma(f)K_S(d\Gamma)$ for $|f|\le1$ local. The transported observable equals
$M(t)=\int\Gamma^{tH}(f)K_S(d\Gamma)$ almost surely by Fubini for each fixed $t$. Use the smooth right-hand expression to expand at zero. Then
$$
 M'(0)=G\cdot\int {\rm Cov}_\Gamma(f,z)K_S(d\Gamma),\qquad
 \|M(t)-M(0)-tM'(0)\|_2\le C t^2 .
$$
The norm is over all variables. In fact the second derivative for a single state is the tilted expectation of $(f-\langle f\rangle)(H-\langle H\rangle)^2$, bounded in absolute value by $2\langle H^2\rangle$. The square is bounded by $4\langle H^4\rangle$. For $0\le u\le1$ the tilted fourth moment at $u$ has uniformly bounded Gaussian mean by $\Gamma(e^{uH})\ge e^{u\Gamma H}$ and Cauchy–Schwarz for $\mathbb E_G H(\sigma)^4 e^{uG\cdot(z(\sigma)-z_\Gamma)}$. Both vector norms are at most one. Jensen and integration of the second derivative give the stated remainder.

Project away the conditional mean over $G$. Because $M'(0)$ is centred, (F2) implies
$$
 \limsup_B \left(\mathbb E\left\|\int{\rm Cov}_\Gamma(f,z)\,dK_S\right\|^2\right)^{1/2}
 \le Ct .
$$
Send $t$ down to zero. With $f=s_0$ this is the vanishing mean of the squares of the averaged covariances from the origin. By stationarity and inclusion of all displacements in $B-B$, of size at most $2^d n$, this proves (F1). Stationarity here requires the information sigma algebra to be equivariant, not the particular coordinates used to encode it.

## 2. The first application and the row information

For $S=J$, property 1 is metastate covariance. For property 2 the marginal of $J'$ approaches the product law of $J$ in TV. Indeed for the Gaussian component of variance $a>0$ of this shape the relative entropy cost in $n$ coordinates is
$$
 \tfrac n2\big(\delta-\log(1+\delta)\big),\qquad
 \delta=t^2/(\beta^2 n a).
$$
It tends to zero. Convolution with the other independent components cannot increase TV. Also $J'-J$ tends to zero in probability on every finite set. Approximate any fixed bounded disorder function in $L^2$ by bounded continuous cylinder functions of the same bound. This proves even $\mathbb E|F(J')-F(J)|^2\to0$. The random shifted pair has law $\nu'(dJ')\kappa_{J'}(d\Gamma')$ by covariance, so TV control of the marginal suffices for fixed bounded functions of the pair as well when comparing **integrals**.

For independent Gibbs draws $\Gamma,\Delta$ given $S$, take independent configurations $\sigma,\tau$ from them. The conditional variance of $z(\sigma)\cdot z(\tau)$ given the states equals
$$
 {\rm tr}(V_\Gamma V_\Delta)
    +z_\Gamma^\top V_\Delta z_\Gamma +z_\Delta^\top V_\Gamma z_\Delta.
$$
Its expectation is at most $\mathbb E\,{\rm tr}(\overline V_S^2)+2\mathbb E\|\overline V_S\|_{\rm op}$ and tends to zero under (F1). By stationarity both empirical overlaps converge almost surely, so the configuration overlap equals the Gibbs overlap almost surely. This statement transfers to pure draws as in [pressure.md](pressure.md). For $S=J$ this proves the conclusion of [Read, Proposition 6](https://arxiv.org/abs/2406.13071) in our setting.

Consequently the Gibbs overlap of an independent pair is preserved almost surely under any fixed common finite tilt. Indeed, the configuration pair under the tilt has a positive density relative to the original conditional pair, so the same limiting constant holds. Taking its conditional mean gives the new Gibbs overlap. This holds for each shape and hence for the total kernel $Q_J(\Gamma,\Delta)$.

Take as added information the row $Q_J(\Gamma,\cdot)$ modulo $\kappa_J$ null sets, encoded by
$$
 L_g(J,\Gamma)=\int Q_J(\Gamma,\Delta)g(\Delta)\,\kappa_J(d\Delta)       \tag{F3}
$$
for a countable family of products of bounded cylinder expectations, including constants. Their span is uniformly dense in continuous functions on the compact space of spin laws, hence dense in $L^2(\kappa_J)$. For a DS representation $Q_J(\Gamma,\Delta)=v(\Gamma)\cdot v(\Delta)$ on independent pairs, equality of rows is equality of vectors almost surely, since sampled vectors belong to the closed span of the support. Equivalently the linear measurements in (F3) separate that span. Standard Borel disintegration can therefore be done using (F3) without selecting common Hilbert coordinates across disorders.

The row is transported by the inverse pullback on its argument under shifts and translations. For a fixed shift, (F3) at the new pair has the old kernel and integrand $g(\Delta^h)$, a continuous function of $\Delta$ approximable by the same algebra. The inverse shift works in the opposite direction. The disorder laws are equivalent. Disintegration at fixed disorder now gives property 1 for the enlarged $S$, and translations give the stationarity used above.

## 3. Second application without a continuity assumption on overlaps

We show (F2) for the enlarged information. In (F3) at the shifted pair replace the kernel by the unshifted one as just proved. For fixed $B,t$ this gives a smooth version in $G$ almost everywhere, since $g$ is a product of $k$ bounded spin expectations. Suppose each factor is bounded by one. For a unit vector $u$, the derivative in direction $u$ of one factor is $t\,{\rm Cov}_{\Delta^h}(f,u\cdot z)$. By Cauchy–Schwarz, summing the $k$ terms, the directional derivative of the integral is bounded in absolute value by
$$
 kt\left(u^\top\overline V_{J'}u\right)^{1/2}.
$$
Here the covariance is averaged over the **unconditioned** metastate at the shifted disorder. The bound is uniform in the fixed first argument of the original kernel. Taking a supremum and using Gaussian Poincaré,
$$
 \mathbb E\,{\rm Var}_G L_g(J',\Gamma')
 \le k^2t^2\mathbb E\|\overline V_{J'}\|_{\rm op}=o(1).
$$
For the last equality use the first application of (F1) and TV comparison, since the operator norm is bounded by one even for this varying observable.

Bounded products and sums of these coordinates and bounded continuous disorder cylinders satisfy (F2), by comparing two independent Gaussian copies at the same starting pair. They generate the information, so bounded continuous functions of finitely many such coordinates approximate each fixed bounded measurable function in $L^2$ with a common bound. The same error transfers asymptotically to the shifted input by the TV comparison of joint laws. Thus (F2) holds. The first two paragraphs of Section 2 about overlap variance now apply with $K_S=\kappa_{J,v}$. In particular, for independent draws at a common label, all sampled cross overlaps are constant **given the two Gibbs states**. Their values may still depend on those two states.

The second application never restricts a product-almost-sure assertion to a diagonal of measure zero. Nor does it imply concentration over the remaining choice of the two states.
