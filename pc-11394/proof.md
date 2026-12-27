# A Cantor remnant with two frequencies, one action and zero net flux

Denis Titov · [Physics Commons PC-11394](https://openrsi.foundation/openrsi-physics/commons/p/PC-011394/)

## 1. Result and scope

**Yes, as an existence question.** On $\mathbb T^2\times\mathbb R$ with coordinates $(x,y,z)$, angles of period one and ordinary volume, we construct a jointly $C^1$ family of volume-preserving diffeomorphisms $F_t$ for $|t|$ small, with a fixed totally irrational vector $(\alpha,\beta)$. Use the lifts specified by the formulas below.

* For $t\le0$, the torus $z=0$ carries the rigid translation by this vector.
* For every small $t>0$ there is no invariant compact torus separating the two ends, even one with folds or another frequency. The signed volume flux through the zero section is zero.
* A minimal invariant Cantor set $K_t$ lies on the old section. Its rotation vector at every point is $(\alpha,\beta)$, with uniformly bounded deviations. The sets are Hausdorff continuous down to the former torus, and their orbits can be matched in angle with rigid orbits with errors uniform for all integer times tending to zero.

This addresses the possibility asked about in the card. We make no assertion of generic persistence, uniqueness of the remnant, analyticity, or behavior in a specific standard map. Continuity of the family is local on the noncompact phase space. The fixed vector has a polynomial lower bound on small divisors, proved in §4. The frequency curve degenerates at the threshold. We give a uniform approximation variant at the end.

[Meiss, Questions VIII](https://arxiv.org/pdf/1501.04364#page=16) asks about remnant topology and rotation. [Meiss on destruction of tori](https://arxiv.org/pdf/1103.0050) and [Fox and Meiss on numerical continuation](https://arxiv.org/pdf/1309.7226), together with [the accelerator-mode study, §6](https://arxiv.org/pdf/1802.10484), give related context. For a different problem, [bochencs, submission 2994 for PC-11393](https://github.com/OpenRSI-Foundation/physics-commons/issues/2994), [pinned proof](https://github.com/bochencs/pc11393-higher-dim-symplectic-torus-remnants/blob/a649b31d9f2122249680d775ea35967961bc6964/PROOF.md), uses Denjoy gap families, symplectic extension and kicks with **one momentum per angle**. We use its gap parametrization and the general extension idea with credit. Here two extensions share one action. The main further step is to exclude *every* separating torus via an integral obstruction with a nonconstant angular test, while the integral against the constant test is zero.

## 2. A necessary balance for a separator

Let $F$ preserve volume and both ends. Write $B=\{z<0\}$. Suppose $F(B)=\{z<H(x,y)\}$ with bounded $H$. If an invariant torus separates the ends, let $A$ be the component of its complement containing the lower end. It is invariant, contains a full lower tail and misses a full upper tail. Thus $e=1_A-1_B$ is supported in a bounded slab and $|e|\le1$. Since
$$
 e-e\circ F^{-1}=1_{F(B)}-1_B ,
$$
testing with any bounded function $w$ of the first angle and changing variables gives
$$
 \left|\int_{\mathbb T^2}w(x)H(x,y)\,dx\,dy\right|
 \le \int_{\mathbb T^2\times\mathbb R}
 |w(x)-w(\pi_xF(x,y,z))|\,dx\,dy\,dz .                                           \tag{1}
$$
We may equally apply this if $F(B)$ is followed by any volume-preserving shear fixing $x,z$ and preserving $B$. The left side remains identical by change of variables in $y$. No regularity of the hypothetical separating surface is used.

## 3. Two building blocks

### 3.1 Opening gaps

Here are details of the circle construction used from [the proof for PC-11393](https://github.com/bochencs/pc11393-higher-dim-symplectic-torus-remnants/blob/a649b31d9f2122249680d775ea35967961bc6964/PROOF.md). For irrational $\gamma$ and small $a>0$, blow up the orbit $s_n=n\gamma\bmod 1$ to closed intervals of lengths
$$
 l_n=\frac{a^4}{(1+a|n|)^2},\qquad D=\sum_{n\in\mathbb Z}l_n=O(a^3).
$$
At a label $s\in[0,1)$ the new left coordinate is $(1-D)s+\sum_{s_n<s}l_n$. Fill each jump at $s_n$ with its interval, using a fractional coordinate $v\in[0,1]$. Extend by unit translations on the line. The collapse $h$ back to labels is continuous and nondecreasing, with $\|h-\mathrm{id}\|_\infty\le D$ in the lift. The gap at label zero is $[0,a^4]$.

On the closed complement $C_{\gamma,a}$ of the open gaps send the labels by $s\mapsto s+\gamma$ and send endpoints to corresponding endpoints. Extend across gap $n$ by assigning derivative
$$
 1+(r_n-1)\psi(v),\qquad r_n=l_{n+1}/l_n ,
$$
where $\psi$ is a fixed smooth nonnegative bump in $(0,1)$ of integral one. This carries the gap onto the next one. The derivative is positive for small $a$ and extends by one on $C_{\gamma,a}$ because $|r_n-1|\le C a/(1+a|n|)$. It integrates to the correct differences between any two points of the closed complement. Indeed the complementary length after subtracting complete gaps is $1-D$ times the label difference, preserved by translation, and the complete gaps acquire precisely their next lengths.

Thus the resulting lift $f_{\gamma,a}(u)=u+\gamma+d_a(u)$ is $C^1$ with
$$
 h f_{\gamma,a}=h+\gamma,\qquad \|d_a\|_\infty\le2D,\qquad
 \|d_a'\|_\infty=O(a),\qquad \|\partial_a d_a\|_\infty=O(a^2).                    \tag{2}
$$
For the parameter estimate hold $(s,v)$ fixed. The coordinate velocity is
$-D's+\sum_{s_n<s} l_n'+v l_n'$ where the final term occurs only on a gap. The sum of absolute derivatives is $O(a^2)$ by $|l_n'|\le 4l_n/a$ and converges locally uniformly for $a>0$. These velocities are continuous in position and parameter since each jump is filled linearly. Equivalently each summand is $l_n'$ times the continuous fraction of gap $n$ lying to the left. The image fraction is
$(v+(r_n-1)\int_0^v\psi)/r_n$ with bounded parameter derivative (differentiate the ratio) vanishing at the endpoints. Its extra velocity is multiplied by $l_{n+1}$ and vanishes uniformly on the tails. Subtract the spatial derivative times the input velocity to pass to fixed input position, by the mean value theorem. This proves (2) and joint $C^1$ regularity including $a=0$ when the gaps close and the map is just translation.

Dense marks and approximation of each endpoint from its exterior side by singleton labels show that $C_{\gamma,a}$ is perfect and nowhere dense. It is a Cantor set. For two independent angles the product of the closed complements is again a Cantor set. On it the product map is minimal if $1,\alpha,\beta$ are rationally independent. In fact the collapse sends each orbit closure onto the whole translation torus by density of irrational translations. Pairs with singleton fibers have dense preimages in the product of the complements, hence every orbit closure contains the entire product. Equation (2) bounds angle errors relative to the corresponding translated labels for every iterate, positive or negative.

### 3.2 A compactly localized area lift

Write $d=d_a$, let $U'=d$ on the line and choose a smooth cutoff $\chi$ equal to one near zero and zero for $|s|\ge1$. For action scale $b>0$ use the mixed generating function
$$
 S(u,P)=(u+\gamma)P+
       \frac{\chi(P/b)}2\,[U(u+P)-U(u-P)].
$$
The correction is periodic even if $U$ has a linear part. Solve $p=S_u$, $Q=S_P$ to map $(u,p)$ to $(Q,P)$. The first derivatives of the correction are $O(\|d\|_\infty)$, and its second derivatives are bounded by
$$
 C(\|d'\|_\infty+\|d\|_\infty/b).
$$
This follows directly from the primitive difference, bounded by $2|P|\|d\|_\infty$. If this second derivative bound is small, $S_{uP}>1/2$. The implicit equations are globally invertible by monotonicity first in $P$ at fixed $u$ and in $u$ at fixed $P$ for the inverse. The identity $dS=p\,du+Q\,dP$ gives area preservation. At $p=0$ one has $P=0$ and $Q=f_{\gamma,a}(u)$. The lift preserves both signs of action and for $|p|\ge b$ it is precisely $(u+\gamma,p)$.

For $(a,b)=(t,1)$ or $(a,b)=(\delta,\delta)$ with $\delta\downarrow0$ the maps approach rigid translation in $C^1$. Differentiating the first derivatives of the correction with respect to the varying parameter gives a bound
$C(\|\partial_t d\|_\infty+|b'|\|d\|_\infty/b)$,
so the lifts extend jointly $C^1$ at zero whenever $\delta$ is smooth and flat there. This two-variable construction can be applied first to $(x,z)$ and then to $(y,z)$, always preserving three-dimensional volume.

## 4. The family

Take $q_j=10^{8^j}$ for integers $j\ge1$, $\alpha=\sum_{j\ge1}1/q_j$, and $\beta=\sqrt 2-1$. Then $\|q_j\alpha\|_{\mathbb R/\mathbb Z}<2q_j^{-7}$. In fact, for a constant $c_*>0$ and all integer pairs $(m,n)\ne(0,0)$, with $L=\max(|m|,|n|)$, one has
$$
 \|m\alpha+n\beta\|_{\mathbb R/\mathbb Z}\ge c_* L^{-17}.
$$
To see this, let $q$ be the first $q_j>L$. The truncation $p/q$ through this term has coprime numerator and denominator, and $0<\alpha-p/q<2q^{-8}$. For $n=0$, $\|mp/q\|\ge1/q$. For $n\ne0$,
$$
 \|mp/q+n\beta\|\ge \|qn\beta\|/q\ge 1/(4Lq^2).
$$
Indeed for $k\ne0$ the nearest integer $h$ to $k\sqrt2$ satisfies $|2k^2-h^2|\ge1$ and $|k\sqrt2+h|\le4|k|$. In both cases the error $2Lq^{-8}$ is less than half the lower bound, and $q\le10^8 L^8$. This proves the estimate and total irrationality. The construction exploits good approximations at the selected frequencies, without needing arbitrarily high approximation exponents.

For $t\le0$ near zero take the integrable map
$$
 (x,y,z)\longmapsto (x+\alpha+t^2 z^2,\ y+\beta+z,\ z).
$$
For $0<t\ll1$, put $s=1/t$, $j=\lfloor s\rfloor$ and $\delta=10^{-3\cdot8^{s+1}}$, so $\delta\le q_{j+1}^{-3}$. Select smooth weights $\lambda_j=1-\rho(s-j)$ and $\lambda_{j+1}=\rho(s-j)$ with $\rho$ increasing from zero to one, constant near each end of $[0,1]$. Thus the weighted expression below matches smoothly at the joins. All other weights are zero. Set
$$
 H_t(x,y)=t\,\psi(y/t^4)\sum_{i=j}^{j+1}\frac{\lambda_i}{q_i}\cos(2\pi q_i x),     \tag{3}
$$
where the bump in $y$ is taken on one period and repeated. This has zero mean. The $x$ derivative is $O(t)$, the $y$ derivative is $O(t^{-3}/q_j)$, and the $t$ derivative is $O((1+t^{-1})/q_j)$. It extends by zero in $C^1$.

Compose the following operations in the indicated order, using the current coordinates at each step.

1. Lift $(x,z)$ by §3.2 for $(\gamma,a,b)=(\alpha,\delta,\delta)$.
2. Subtract $\alpha\,\sigma((|z|-s)/\delta)$ from $x$, where the smooth step $0\le\sigma\le1$ is zero on $(-\infty,0]$ and one on $[1,\infty)$.
3. Lift $(y,z)$ for $(\gamma,a,b)=(\beta,t,1)$.
4. Send $z$ to $z+H_t(x,y)$.
5. Send $y$ to $y+z$.

These operations are globally invertible and preserve volume. Step 2 is an angular shear, identically zero near the section. Its transition moves out of every fixed compact set as $t\downarrow0$. Its derivative can be large far from the section. The bounds above give a jointly $C^1$ family on phase space including $t=0$. It preserves the two ends. Both lifts and step 2 preserve $B$, so (1) applies with (3), including the final shear. In particular the net flux vanishes.

For $t>0$ the set
$$
 K_t=C_{\alpha,\delta}\times C_{\beta,t}\times\{0\}
$$
is invariant, since the kick is supported in the interior of the label-zero gap of the second angle. The induced map is exactly the product in §3.1. The largest gap lengths are $\delta^4$ and $t^4$, so $K_t$ approaches the zero section in Hausdorff distance. At positive parameters the labeled coordinates vary uniformly continuously locally in $t$ by the length estimates, giving Hausdorff continuity there as well. All the rotation and minimality assertions follow from §3.1. In particular each orbit in the set stays within $O(\delta^3+t^3)$ of a rigid orbit for all times in the angle lifts, and every rigid orbit has such a representative.

## 5. Excluding all separating tori

Choose an active $i$ with $\lambda_i\ge1/2$, set $q=q_i$ and use $w(x)=\cos(2\pi qx)$ in (1). Orthogonality and the integral of the gap bump give
$$
 \int w H_t=\frac{t^5\lambda_i}{2q}\ge\frac{t^5}{4q}.                            \tag{4}
$$
Only steps 1 and 2 affect $x$. In $|z|\le\delta$ use the trivial bound 2 for the change in $w$. In $\delta<|z|\le s$ the change is bounded by $2\pi\|q\alpha\|\le4\pi q^{-7}$, since the lift keeps the action unchanged there. The two outer transition layers have total thickness $2\delta$, and beyond them the first angle is unchanged. Thus the right side of (1) is at most
$$
                 8\delta+8\pi s q^{-7}.
$$
After division by $t^5/(4q)$ this is bounded by $32(j+1)^5 q_j^{-2}+32\pi(j+1)^6 q_j^{-6}\to0$. This contradiction is uniform through every change of the active frequency. It proves the assertion for **every** sufficiently small positive parameter. It also precludes any invariant lower end region agreeing with $B$ off a bounded slab.

## 6. Two checks on localization

If step 2 is omitted, the same argument excludes all invariant separating tori in $|z|\le s$, since the identity preceding (1) only integrates the change against $e$, supported in that slab for such a torus. Thus the far shear is dispensable for actual local breakup.

There are also globally small examples without the large far shear along the sequence $t=1/j$. Replace step 2 by subtraction of
$(\alpha-r_j)\sigma((|z|-b_j)/b_j)$ with $r_j=\sum_{i\le j}1/q_i$ and $b_j=q_j^{-3}$. The perturbation of that shear in uniform $C^1$ norm is $O(q_j^{-5})$ because $|\alpha-r_j|<2q_j^{-8}$. For $|z|\ge 2b_j$ the angle shift is $r_j$, an exact period of the test at $q_j$. The full right side of (1) is at most $8b_j$, again smaller than (4). These modified maps approach $F_0$ uniformly with first derivatives on the entire cylinder in the specified lifts. They are a separate sequence. The family in §4 already proves the continuous-parameter assertion.

## 7. What can change with the same incoming branch

The main remnant is a **fat** Cantor set on the old section. Its section area is $(1-D_x)(1-D_y)$, where $D_x,D_y$ are the inserted lengths in the two circles. Its three-dimensional volume is zero. The following two variants retain the complete precritical family, zero flux and the exclusion of all separating tori.

* For positive parameters replace the first lift by the rigid shift $\alpha$, keeping step 2. The product $\mathbb T\times C_{\beta,t}\times\{0\}$ is a minimal remnant with circle components, by the same singleton-fiber argument. The bound on the right of (1) only improves.
* To remove every compact remnant with the prescribed vector, use that rigid first lift with shift $\alpha-\delta$ and replace $\alpha$ by $\alpha-\delta$ in the outer shear. Keep the other operations, with $0\le\sigma\le1$. In the core the deviation of the angular test increases by at most $2\pi q\delta$, giving at most $4\pi s q\delta$ extra in (1). Relative to (4) this is at most $16\pi(j+1)^6/q_j$, which tends to zero. Yet every first-angle increment lies in $[0,\alpha-\delta]$, excluding the target even modulo one. This variant also extends jointly $C^1$ at zero.

Consequently the continued vector can be realized by a totally disconnected minimal set, can occur on a minimal set with entire circle components, or can be absent. The examples concern the class in the card. They do not classify all possible remnants.
