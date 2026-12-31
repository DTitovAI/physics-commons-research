# A uniform high-rate regime for the Pauli collision inequality

Denis Titov (DTitovAI) · [PC-91581](https://github.com/OpenRSI-Foundation/physics-commons/issues/15752) · Partial result

## 1. Statements

Use the Pauli group modulo phases, written additively as $G^m$, $G=\mathbb F_2^2$, with the symplectic pairing $[\, ,\, ]$. Write $r=m-k$ and let $S$ be the isotropic subspace of dimension $r$. Let $R$ be $2^k$ times the conditional collision in the question. The target is $R\le 1$.

**Theorem 1 (simultaneous bound).** Fix any $\alpha<\log_2(168/127)=0.4036327\ldots$, with $\alpha\ge0$. For every $r\le\alpha m$, a uniformly random isotropic $r$-space satisfies the **exact** inequality $R\le1$ simultaneously for all iid Pauli laws with $\sum p_a^2\le 1/2$, except for a fraction at most $O_\alpha(e^{-c_\alpha m})$ of spaces, $c_\alpha>0$. Randomness here refers to the code. For a qualifying code the inequality holds at that finite length, with no additive error and with the law free to depend on the code.

**Theorem 2 (deterministic test).** Suppose that for each $0\ne t\in S$ and each $g\in\{X,Y,Z\}$ there are at least $4r+44$ sites with $t_i\notin\{0,g\}$. Then the same conclusion holds for every admissible iid law. The constants are sufficient. Section 3 gives a finer test on the sphere, also for different local laws.

These results allow checks failing to commute at individual sites and spectra outside the inequalities $x\ge yz,\ y\ge zx,\ z\ge xy$. For example repeat the two rows $(X,Y,Z)$ and $(Y,Z,X)$ in 26 blocks. There are 78 sites, the rows commute globally, and each nonzero row combination has 52 positions off each axis. This meets Theorem 2 even for $(p_I,p_X,p_Y,p_Z)=(2/3,1/6,0,1/6)$, whose smallest attenuation $1/3$ is less than $4/9$. There are also families of unbounded rank by Theorem 1.

[Chen et al.](https://arxiv.org/abs/2611.34474) provide the noisy-memory setting. The [analysis by trureturing](https://the-omega-institute.github.io/trureturing-mdbook/Library/Divergence/chen2026noisyquantummemory.html) includes Fourier methods, single-generator and spectrally restricted results. [Soga's #15852](https://github.com/gawakkyu0603-bit/physics/blob/d7933aabceb8b33d06b4b0f9d7ae51d98f84b6a6/OpenRSI-Physics/physics-commons-pc91581/proof.md) covers locally commuting checks with no rank restriction. Here the new steps are a lower bound for the numerator's Fourier coefficients by truncating a positive polynomial, a reciprocal-denominator estimate, and a uniform control over laws by counting compositions of Pauli strings. No claim about the optimal rate cutoff is intended.

## 2. Two functions on the syndrome space

Use the uniform average $\langle\cdot\rangle$ on $S^*$. For each error $e$, the syndrome is $s(e)=[\,\cdot\,,e]|_S$. Set
$$
 Q(s)=2^r q_s,\qquad N(s)=2^{k+2r}\sum_\ell P(s,\ell)^2.
$$
Thus $R=\langle N/Q\rangle$ with a zero term at $Q=0$. Use normalized Fourier coefficients indexed by $t\in S$, with characters $(-1)^{s(t)}$. Allow independent site laws $p_i$. Write
$$
 \lambda_i(g)=\sum_{a\in G}(-1)^{[g,a]}p_i(a),\qquad
 A_t=\widehat Q(t)=\prod_i\lambda_i(t_i),\qquad
 \kappa_i=2\sum_a p_i(a)^2.
$$
In particular $A_0=1$. Two errors contribute to the same square exactly when their difference lies in $S$. Since $k+r=m$, this gives
$$
 N_t:=\widehat N(t)=\sum_{a\in S}\prod_i M_i(t_i,a_i),\qquad
 M_i(g,b)=2\sum_{e\in G}(-1)^{[g,e]}p_i(e)p_i(e+b). \tag{1}
$$
At a site omit $i$ and call the three nonconstant coefficients $x,y,z$, with $x$ corresponding to a specified $g\ne0$. Direct Fourier inversion gives
$$
 M(0,0)=\kappa=(1+x^2+y^2+z^2)/2,\quad
 M(0,g)=1-\kappa+x^2,\quad
 M(g,0)=x+yz,\quad M(g,g)=x-yz.
$$
The remaining $M(g,b)$ for $g\ne0$ vanish by pairing $e$ and $e+b$.

## 3. A positive polynomial on the threshold sphere

Assume $\kappa_i=1$ for all $i$. Translate each error law by a fixed Pauli so $x,y,z\ge0$. Indeed a strictly negative product of signs would force $1\ge |x|+|y|+|z|$ by Fourier inversion, incompatible with the unit sphere for three nonzero entries. For a zero entry the same inversion forces the two remaining absolute values to sum to at most one, so only a single unit entry survives. Translation just permutes syndromes and their classes.

Fourier inversion also gives $|y-z|\le1-x$ and $y+z\le1+x$. Squaring yields
$$
 x(1-x)\le yz\le x(1+x).
$$
For $g\ne0$ define $u(g)=yz/x$ when $x>0$, and $u(g)=1$ when $x=0$. Put $b(g)=1/(1+\min(1,u(g)))$ and $b(0)=1$. These weights are continuous on the sphere in the absolute attenuations, including the axes. They obey
$$
 x\le b(g)\le 1/(2-x).
 \tag{2}
$$
The lower bound uses $u\le(1-x^2)/(2x)$ and $2x/(1+2x-x^2)\ge x$.

**Lemma.** $N_0=1+\sum_{t\ne0} A_t^2$ and $N_t\ge A_t L_t$ with $L_t=\prod_i b_i(t_i)^{-1}$.

The first assertion follows from (1). For the second let $J$ be the support of $t$, and let $K\le S$ consist of $a$ such that $a_i\in\{0,t_i\}$ on $J$. Write $a_i=\xi_i(a)t_i$ there with $\xi_i$ linear on $K$. If $A_t=0$, one factor in every product in (1) is zero. Otherwise
$$
 N_t/A_t=\sum_{a\in K}\prod_{i\notin J}\lambda_i(a_i)^2
                \prod_{i\in J}\big(1+(-1)^{\xi_i(a)}u_i(t_i)\big). \tag{3}
$$
Every coefficient in this polynomial is nonnegative. Each is the sum over $K$ of a character times $\prod_{i\notin J}\lambda_i(a_i)^2$. The latter is an expectation of characters by using the differences of two independent errors outside $J$. Summing each character over $K$ gives zero or $|K|$. We may therefore lower each $u$ to $\min(u,1)$. Now every summand is nonnegative and $a=0$ alone gives $L_t$. This step allows mixed local Pauli directions.

Let $B=\sum_{0\ne t\in S}\prod_i b_i(t_i)$. **If $B\le1/2$, then $R\le1$.** Indeed $D=\sum_{t\ne0} A_t\le B$ by (2), so $|Q-1|\le D<1$. The exact identity $1/Q=2-Q+(Q-1)^2/Q$ gives
$$
 (1-D^2)R\le 1-\sum_{t\ne0} A_t(N_t-A_t).
$$
By weighted Cauchy,
$$
 D^2\le \sum_{t\ne0} A_t^2(L_t-1)\sum_{t\ne0}1/(L_t-1),
 \qquad \sum_{t\ne0}1/(L_t-1)\le B/(1-B)\le1.
$$
This proves the assertion, including the empty sum when $r=0$.

## 4. Size of the three weights

On the sphere,
$$
 b(X)+b(Y)+b(Z)\le 2+1/42. \tag{4}
$$
For three positive entries, the pair products of the three $u$'s are $x^2,y^2,z^2$, summing to one. Thus at most one $u$ exceeds one. Without truncation the sum of the three reciprocals $1/(1+u)$ is at most two, since after clearing denominators the condition is $1\le\sum_{i<j}u_i u_j+2u_1u_2u_3$. If $xy/z>1$ is truncated, let $v=yz/x$, $w=xz/y$. We have $vw=z^2$ and $v+w=z(1-z^2)/(xy)\ge1-z$. The excess over two is
$$
 \frac{1-v-w-3z^2}{2(1+v+w+z^2)}
 \le \frac{1/12}{2(7/4)}=\frac1{42},
$$
where a nonpositive numerator already suffices. Axes give sum two directly.

## 5. Passing from the sphere to the ball

For $c_0=1$, $0\le c_g\le1$, set $Z_S(c)=\sum_{0\ne t\in S}\prod_i c_{t_i}$. The following two tests suffice.

* For an iid law with $\kappa\le1-\delta$ use $c_g=|\lambda(g)|$ and $d_g=1-\kappa+\lambda(g)^2$ at $g\ne0$, with $c_0=d_0=1$. Then $Q\ge1-Z_S(c)$ and $N_0\le\kappa^m+Z_S(d)$ by (1). Thus $Z_S(c)+Z_S(d)\le\delta<1$ suffices. The three nonidentity weights have sums bounded respectively by $\sqrt3$ and $2-\kappa\le3/2$. They are in $[0,1]$.
* If $\kappa>1-\delta$, write the law as a convex combination of spherical laws within Euclidean distance $\sqrt{2\delta}$ of it. To see this, in the current positive support of size at least three, take a unit direction perpendicular to the probability vector and to the all-ones vector. Split at both endpoints of the line segment in the ball and simplex. Each step has length at most $\sqrt{1/2-\|p\|^2}$ using the original $p$, since squared norm increases by the squared step. Each branch reaches the sphere or drops support. Two steps suffice since a law on at most two letters feasible for the ball is on the sphere. Take $c_g$ to be the maximum of $b(g)$ over these spherical components for each $g$. If $Z_S(c)\le1/2$, Section 3 applies to **every** sequence of components, even though they can differ across sites. Finally $\|v\|_2^2/(\sum v_j)$ is convex on nonnegative vectors with its zero extension by the perspective inequality. Thus $R$ is convex separately in each site law, proving the same bound for the original product. This step avoids extrapolating from iid boundary points by joint convexity in the common law.

For Theorem 2 take $\delta=1/1024$. Choose an axis of largest absolute attenuation of the given law. The other two entries are at most $1/\sqrt2$ in magnitude. For the first test their $d$ weights are at most $(1+\lambda^2)/2\le3/4$. For the second test each component changes each attenuation by at most $2\sqrt{2\delta}$ by Cauchy, so the other two magnitudes stay below $4/5$. Their $b$ weights are at most $5/6$ by (2). In either case each enumerator is bounded by $2^r(5/6)^{4r+44}<2^{-11}$, proving the claim.

## 6. Simultaneous typicality

Take $\eta>0$ small enough that $2^\alpha(3+1/42+\eta)<4$. On the compact sphere of feasible laws the $b$ weights after taking absolute values are uniformly continuous by Section 3. Choose a fixed $0<\delta<1$ so that two spherical laws at distance at most $2\sqrt{2\delta}$ differ in each $b$ by at most $\eta/3$. Thus all three uses of the enumerator in Section 5 require only weights with $\sum_{g\ne0}c_g\le 2+1/42+\eta$, by (4).

Group nonzero strings by their four letter counts. For each type maximize the common monomial over this compact weight domain. Sum these maxima over the nonzero strings of $S$ and call the result $U_S$. For a uniform isotropic $r$-space, each nonzero string belongs with probability $(2^r-1)/(4^m-1)$ by transitivity (extend the string to a symplectic basis). For each type, its number of strings in the ambient space times its maximum monomial is at most $(3+1/42+\eta)^m$ by the multinomial expansion at that type's maximizing weights. Therefore
$$
 \mathbb E U_S\le (m+1)^4\frac{2^r-1}{4^m-1}(3+1/42+\eta)^m .
$$
By Markov the fraction with $U_S>\delta/2$ is exponentially small. Every other space meets all the tests simultaneously. This proves Theorem 1.

## 7. Scope and reproduction

The estimates do not force the bound on an exceptional space. In particular, the sufficient test $B\le1/2$ can fail even for a single weight-one check along a noiseless axis. That instance itself is easy. The universal assertion in PC-91581 remains open here. The proof uses finite sums and the analytic bounds above. [The check](check.py) independently groups actual error strings into classes, verifies the Fourier identities, and checks a mixed example with 78 sites via exact arithmetic.
