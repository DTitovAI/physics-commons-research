# Quadratic one-bit error near the Bell point with affine response tables

Denis Titov · Independent researcher · [PC-283](https://openrsi.foundation/openrsi-physics/#commons/p/PC-283)

## 1. The approximation problem

Set $c=2p-1$, $Z=(0,0,1)$, $s=\sqrt{1-c^2}$ and $T=\operatorname{diag}(s,-s,1)$. On unit Bloch directions $x,y$ the target on signs $a,b$ is
$$
 P_c(a,b\mid x,y)=\tfrac14(1+ac x_z+bc y_z+ab\,x^\top T y).
$$
Write $\sigma$ for uniform probability on the sphere. Use jointly measurable response functions. A seed, independent of the inputs, supplies Bob with two tables $f_0,f_1$ of signs on the sphere. Alice can use the seed and $x$ to choose a sign and a slot by any probability kernel. Private coins can be included in the seed. Bob receives only the slot bit and uses that table at $y$. The two tables may be arbitrarily dependent.

Let $\epsilon$ be worst-input total variation distance of the four probabilities from $P_c$. An affine table is $\operatorname{sgn}(w\cdot y-\tau)$ with $\|w\|=1$, $|\tau|\le1$, including arbitrary measurable choices on ties. Constants are included. A zero normal and an unconstrained tie over the entire sphere would not be an affine table in this definition.

**Theorem.** There are absolute $k,K,c_*>0$ such that for $0<c<c_*$,
$$
 k c^2 \le \inf_{\rm affine}\epsilon
 \le \inf_{\rm centered}\epsilon \le K c^2. \tag{1}
$$
Centered means $\tau=0$. More generally, given any protocol and any two affine approximants $g_j$ chosen with the seed before the inputs, let
$$
 d=\mathbb E\sum_{j=0}^1\sigma\{y:f_j(y)\ne g_j(y)\}.
$$
Then $\epsilon+d\ge k c^2$. Thus every exact unrestricted simulation, if it exists, must depart from affine tables by at least this much in expected angular area. One can take the infimum over approximants. For example the infimum can be approached measurably using a countable dense parameter set since affine ties are area-null.

The constants in the lower bound are existential. This result concerns the order of the error, not its leading coefficient. It does not exclude exact unrestricted one-bit simulation. Degenerate projective tests may be handled by executing any fixed nondegenerate input on that side and overwriting its output. The retained marginal incurs at most the same error.

**Relation to previous work.** [Pirinen, #207](https://github.com/OpenRSI-Foundation/physics-commons/issues/207) and [#230](https://github.com/OpenRSI-Foundation/physics-commons/issues/230) already exclude exact centered and affine models in explicit intervals. We use the steering argument, the two-band geometry, control of offsets and the idea of forcing a shallow northern offer with a deep southern partner from those works. The new lower estimate uses a signed planar test at the shrinking steering scale, with the error of flattening the affine threshold controlled after integration over Alice. This avoids applying exact inversion at a shrinking cap in a noisy experiment. The matching upper construction tilts both proposals and the score in the choice method of [Degorre, Laplante and Roland](https://arxiv.org/abs/quant-ph/0507120). See [comparisons and checks](review.md).

## 2. A matching upper bound

Let $R=\operatorname{diag}(1,-1,1)$. Draw two independent normals $w$ with density $1+cw_z$ relative to $\sigma$. On each put
$$
 t=|x\cdot Rw|,\qquad L=t+c(1-t)w_z .
$$
Choose the larger $L$, announce $a=\operatorname{sgn}(x\cdot Rw)$ and send the winning index. Bob returns $\operatorname{sgn}(w\cdot y)$.

Under the untilted law, $t$ is uniform on $[0,1]$. Given $t$, write $z(t)=w_z=\pm x_z t+\sqrt{1-t^2}\,v_z$ using an independent fair sign and a uniform unit vector $v$ perpendicular to $Rx$. Then $\mathbb E z(t)=0$ and $g(t)=(1-t)z(t)$ is uniformly Lipschitz with constant at most 4. This follows by differentiating, using $(1-t)t/\sqrt{1-t^2}\le1$. For $c<1/8$ the score is strictly increasing at fixed sign and $v$, with no atoms. Its distribution function $F$ under the tilted proposal satisfies
$$
 F(u)=u+O(c^2)\quad(c\le u\le1),\qquad F(u)=O(c)\quad(u<c).
$$
Indeed for $c\le u\le1$ the inverse endpoint $t_*$ lies in $[0,1]$ and equals $u-cg(u)+O(c^2)$ by the Lipschitz bound. Average $t_*+c\int_0^{t_*}z(t)dt$ and replace the integral endpoint by $u$ at a cost $O(c^2)$ after multiplication. For smaller $u$ necessarily $t\le 2c$ when $L\le u$. Constants are independent of $x$.

The winning density is $2(1+cw_z)F(L)$. For $t>2c$ this equals $2(t+cw_z)+O(c^2)$, and for $t\le2c$ it is $O(c)$. The ideal outcome-weighted normal densities are
$$
 q_a(w)=2(cw_z+a\,x\cdot Tw)_+ .
$$
They have masses $(1+ac x_z)/2$, and integrating against the hemisphere sign gives $(cZ+aTx)\cdot y/2$ by antipodal symmetry. This is the directional representation used by [Renner and Quintino](https://arxiv.org/abs/2207.12457). Since $\|T-R\|\le c^2$, for $t>2c$ only the chosen outcome has positive target density. For $t\le2c$ both densities are $O(c)$ on a set of area probability $2c$. The joint laws of $(a,w)$ differ by $O(c^2)$ in total variation. Processing $w$ with Bob's rule proves the upper bound for all inputs.

For example $K=26$ works for $c<1/8$. For $u\ge c$ the inverse endpoint has remainder at most $4c^2$ and the integral endpoint contributes at most another $c^2$. Thus for $t>2c$ the integrated absolute discrepancy, before the factor $1/2$ in total variation, is bounded by $(10(1+c)+2+2)c^2\le16c^2$ using $F(L)$, the cross term and the change from $R$ to $T$, respectively. For $t\le2c$, $F(L)\le4c(1+c)$, since $L\le3c$ and any competing score is at least its absolute projection minus $c$. The winning density is at most $8(1+c)^2c$ and the sum of the ideal densities at most $2(c+t+c^2)$ (use $(u+v)_++(u-v)_+\le2u_++|v|$). Together these cost at most $17c$ pointwise. This gives $(16+2\cdot17)c^2/2<26c^2$.

## 3. Consequences of a putative smaller error

Suppose along a sequence $c\downarrow0$ we had $\epsilon+d=o(c^2)$. Replace the tables by their affine approximants while retaining Alice's rule, including all randomness used in it. For every $x,y$ the new error is bounded by
$$
 e(y)=\epsilon+\mathbb E\sum_j {\bf1}_{f_j(y)\ne g_j(y)},\qquad \int e\,d\sigma=o(c^2). \tag{2}
$$
All selections below use these approximants. Use
$$
 p_a=(1+ac x_z)/2,\qquad n_a=(cZ+aTx)/(1+ac x_z).
$$
Conditioned on $a$, the target Bob mean is $n_a\cdot y$, with $\|n_a\|=1$. For uniform $x$, each $n_a$ has sphere density bounded by an absolute constant when $c<1/4$. Indeed its height is $(c+a x_z)/(1+ac x_z)$ and the azimuth is a rotation or reflection of uniform azimuth. This density bound persists after taking a uniform point on a circle of any fixed angular radius about $n_a$, by rotation invariance. In estimates involving a chosen $a$ we can sum over both $a$.

Call a selected table usable at that outcome if $n_a\cdot w\ge|\tau|$. Otherwise either Bob misses the required positive sign at $n_a$ or he misses the negative sign at $-n_a$. The target joint probability of each such error with Alice outcome $a$ is zero. Thus with uniform $x$ the probability of unusable selection is $o(c^2)$ by (2). Equality is allowed in usability.

We record two bounds.

* For either offered table $\mathbb E|\tau|=O(c)$. For a usable winner with $n_a\cdot w\le3c$, a uniform query on the circle of radius $12c$ about $n_a$ has $w\cdot y<0$ on at least a fixed fraction of its azimuths, for small $c$. This follows by writing the projection as $(n_a\cdot w)\cos(12c)+\sqrt{1-(n_a\cdot w)^2}\sin(12c)\cos\phi$. At such a query at least one of the two signs at $y,-y$ is wrong relative to $+,-$, regardless of offset. Target miss probabilities, including Alice outcome $a$, are at most $(1-\cos(12c))/2$ each. Integrating (2) as above shows that these near-boundary selections have probability $O(c^2)$.
  
  For an offer $(w,\tau)$ and its partner $(v,\tau')$, intersect
  $|x\cdot Tw|<(|\tau|-2c)_+$ and $|x\cdot Tv|<c$. The first offer is unusable for either outcome. The partner satisfies $n_a\cdot v\le 2c/(1-c)\le3c$. The intersection has sphere probability at least $2c(|\tau|-2c)_+/\pi$. In general two absolute-projection bands of widths $u,v$ on unit normals have intersection at least $2uv/\pi$. At fixed projection radius in the span, the two arcs modulo $\pi$ have minimal intersection at orthogonality. At orthogonality condition on the first Cartesian coordinate. The other band's conditional probability is at least $2\arcsin(v)/\pi$. Parallel normals satisfy the same bound directly, and shortening the normals enlarges the bands. This proves the offset assertion after averaging over the seed.
* For any fixed $b>0$ the probability that both offered normals have heights below $-b$ tends to zero. On such a pair the two bands $|x\cdot Tw_j|<cb/2$ force unusability for both outcomes and both offers. Their intersection has probability at least $c^2b^2/(2\pi)$. Use the $o(c^2)$ bound.

## 4. A positive supply of forced pairs

Pass to a subsequence along which the joint law of offered normals converges weakly to $Q$. Let $M$ be the sum of its two marginals. For each fixed $x$, the outcome-weighted winning normal measures converge to
$$
 2(a\,Rx\cdot w)_+\,d\sigma(w).
$$
Here is the fixed-scale argument, following the hemisphere inversion of [#207](https://github.com/OpenRSI-Foundation/physics-commons/issues/207). Replacing a cap by its centered hemisphere has mean error over Bob directions at most $\mathbb E\sum_j|\tau_j|/2=O(c)$. For any weak limit $\mu_a$ of the winning submeasure, (2) thus gives mass $1/2$ and sign transform $a Rx\cdot y/2$ almost everywhere. Weak passage is justified by integrating against continuous functions of $y$, since the resulting functions of $w$ are continuous by dominated convergence. The sign transform determines the odd part of a measure. On degree $l$ odd, its spherical harmonic multiplier is
$\int_0^1 P_l(t)dt=(P_{l-1}(0)-P_{l+1}(0))/(2l+1)\ne0$
by Funk–Hecke and the alternating nonzero even Legendre values at zero. Spherical polynomials are dense. Thus $\mu_a$ minus its antipodal image equals $2a(Rx\cdot w)d\sigma$. The positive part already has mass $1/2$ and is dominated by $\mu_a$. This proves the convergence.

The winning measure is dominated by the offer sum. Consequently $M\ge2|Rx\cdot w|d\sigma$ for each $x$. Taking the supremum of densities over a countable dense set gives $M=2\sigma$ by mass. Section 3 implies that $Q$ has no strictly southern pair (apply weak convergence to open sets). Since the equator is null and the mean number of southern offers is one, almost every limiting pair is mixed.

Fix a small height $h>0$ and $b=h^{2/3}$. With probability at least
$$
 h/2-(h^2+b^2)/2\ \ge\ h/3
$$
under $Q$, the northern height is in $[h/2,h]$ and the southern depth exceeds $b$. Indeed the first event alone has probability $h/2$. If the partner is shallow then the winner at $x=Z$ is in $[-b,h]$, whose limiting mass is $(h^2+b^2)/2$. This argument can be made before taking limits by bounding the probability that both offers lie in $[-b,h]$ by the polar winning mass. Boundary latitudes are null. Thus at least $h/4$ of the actual pairs have this geometry for all sufficiently small $c$ in the sequence.

With these pairs write $w$ for the northern and $v$ for the southern offer. Use uniform Alice settings in the intersection
$$
 |x\cdot Tw|<ch/4,\qquad |x\cdot Tv|<cb/2.
$$
Its probability is at least $c^2hb/(4\pi)$. The southern table is unusable and for both outcomes $ch/8\le n_a\cdot w\le2ch$. Put $\ell=ch$. Thus for the selected normal, averaging over $x$ and the seed,
$$
 \Pr\{h/2\le w_z\le h,\quad \ell/8\le n_a\cdot w\le 2\ell,\quad
        |\tau|\le n_a\cdot w\}
 \ge c^2h^2 b/(16\pi)-o_h(c^2). \tag{3}
$$
The rest of the proof bounds this same probability from above. The order of limits is important. We first take $c$ small at fixed $h$.

[Sections 5–7 · Proof of the localized upper estimate and contradiction](strip.md).
