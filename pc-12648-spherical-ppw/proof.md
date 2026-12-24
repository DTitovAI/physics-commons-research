# A whole-sphere counterexample at fixed first Dirichlet eigenvalue

## 1. Statement and scope

The answer to [PC-12648](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12648) is **no**. Write $B_a$ for a geodesic cap in the unit sphere $S^n$ with first Dirichlet eigenvalue $a$. In $S^3$ remove the eight closed geodesic balls of radius $1/1000$ centred at the positive and negative coordinate vectors of $\mathbb R^4$. The remaining connected smooth domain $\Omega$ has $a=\lambda_1(\Omega)\in(0,13/1000)$ and
$$
 \lambda_2(B_a)<3+200a^3<3+a/7\le\lambda_2(\Omega).
$$
Sections 2 and 3 suffice for this explicit counterexample.

More generally let $\Omega_r\subset S^n$ omit the $2(n+1)$ closed radius-$r$ balls at the signed coordinate vectors. For every fixed $n\ge2$, as $r\downarrow0$ with $a=\lambda_1(\Omega_r)$,
$$
 \lambda_2(B_a)=n+o(a),\qquad \lambda_2(\Omega_r)=n+a+o(a).
$$
The linear coefficient for the perforated domains is optimal. Over all connected open subsets of $S^n$ with $\lambda_1=a$,
$$
 \sup \lambda_2=n+a+o(a)\quad(a\downarrow0).
$$
The claim concerns the small-$a$ regime and does not identify an exact maximizer at fixed positive $a$.

The comparison established for hemispherical domains by [Ashbaugh and Benguria, Theorem 1.1 and discussion on pp. 4–5](https://arxiv.org/pdf/math/0008088#page=4) is unaffected. The issue here is the extension to the whole sphere, also discussed in the [2012 survey, Section 6](https://link.springer.com/article/10.1007/s13373-011-0017-0). We follow the catalogue suggestion to compare several holes with one at matched fundamental eigenvalue.

## 2. A lower bound for symmetric domains

Use probability area measure $d\mu$ on the sphere. Write $E(u)=\int|\nabla u|^2\,d\mu$ and take real functions, extending Dirichlet functions by zero. We use the variational principle and the first three distinct eigenvalues $0,n,2(n+1)$ on the full sphere. Indeed restrictions of homogeneous harmonic polynomials of degree $k$ have eigenvalue $k(k+n-1)$ by the polar Laplacian. The harmonic decomposition of polynomials and their density on the sphere give completeness. The $n$-eigenspace is the linear functions of the ambient coordinates.

Let a domain be invariant under all signed coordinate permutations, and suppose $0<a=\lambda_1\le1$. We prove
$$
 \lambda_2\ \ge\ n+\frac{a}{6+a/(n+2)}\ \ge\ n+a/7.                  \tag{1}
$$
Choose a real unit vector $u$ of mean zero in the span of the first two Dirichlet eigenfunctions. Such a vector exists by one linear condition. In particular $E(u)\le\lambda_2$. Write $u=\ell+w$ using the orthogonal projection $\ell$ onto the full-sphere linear harmonics. Put $L=\|\ell\|_2^2$ and $\delta=E(u)-n$. By the full-sphere spectrum
$$
 \delta=E(w)-n\|w\|_2^2,\quad \|w\|_2^2\le\delta/(n+2),\quad
 E(w)\le(1+n/(n+2))\delta.
$$
If $L=0$, then $\delta\ge n+2$ and (1) holds. Otherwise average over the finite symmetry group with uniform weights, denoting composition by $g$ with a subscript. Pointwise,
$$
 \operatorname{avg}_g\ell_g^2=L,\qquad
 \operatorname{avg}_g|\nabla\ell_g|^2=nL.
$$
For $\ell(x)=b\cdot x$, sign changes suppress the off-diagonal terms and the permutations average the squared coordinates. Thus $L=|b|^2/(n+1)$. The second formula follows from $|\nabla\ell|^2=|b|^2-\ell^2$.

The key trial function for the **first** eigenvalue on this same domain is
$$
 F=\operatorname{avg}_g\ell_g u_g
   =L+\operatorname{avg}_g\ell_g w_g.
$$
The first expression is in $H^1_0$ by symmetry. It has integral $L$, hence $\|F\|_2^2\ge L^2$. In the second expression the gradient of the constant part vanishes. Pointwise Cauchy-Schwarz in the group average followed by the triangle inequality in $L^2$ gives
$$
 aL^2\le E(F)
 \le L\left(\sqrt{E(w)}+\sqrt n\,\|w\|_2\right)^2
 \le 6 L\delta .                                                  \tag{2}
$$
The last coefficient uses $(\sqrt2+1)^2<6$. Since $L\ge1-\delta/(n+2)$, division by $L$ gives (1). This avoids any perturbation argument for a multiple eigenvalue.

## 3. Explicit example in dimension three

The balls centred at the eight signed axes have pairwise centre distances at least $\pi/2$. For $r=1/1000$ even the doubled balls are disjoint. Their exterior is connected, as paths through any of the disjoint balls can be detoured around them. The boundary is smooth and $a>0$ by the Dirichlet principle (or by the full-sphere Poincaré inequality applied to functions vanishing on a set of positive area).

On $S^3$ the normalized radial density at distance $t$ from a pole is $(2/\pi)\sin^2t$. Use a function zero in each hole, rising linearly to one for $r<t<2r$, and one elsewhere. Its energy and mass give
$$
 a\le
 \frac{8(2/3)(7/3)r}{1-8(2/3)(2r)^3/3}<13r,
$$
using $\pi>3$ and $\sin t\le t$. This is an upper bound on the actual eigenvalue. We keep that actual $a$ for matching the cap.

Let $\rho$ be the radius of the omitted ball of the comparison cap. The cap has radius $\pi-\rho$ from its own centre. Its first eigenvalue satisfies
$$
 1+a=\left(\frac{\pi}{\pi-\rho}\right)^2,\qquad
 \rho=\pi(1-(1+a)^{-1/2})\le\pi a/2<2a.
$$
Indeed in distance $s$ from the cap centre the positive radial first mode is proportional to $\sin(\pi s/(\pi-\rho))/\sin s$. This is regular at zero, solves the radial equation by differentiation and vanishes at the boundary. Positivity identifies the first eigenvalue.

For a transverse coordinate $x$ orthogonal to the omitted pole and a radial cutoff $\chi$ in distance $t$ from that pole, integration by parts with $-\Delta x=3x$ gives
$$
 E(x\chi)-3\|x\chi\|_2^2=\int x^2|\nabla\chi|^2\,d\mu .            \tag{3}
$$
Take $\chi$ zero up to $\rho$, rising linearly to one at $2\rho$ and one thereafter. The product is Dirichlet and orthogonal to the radial first mode by reflection. Its mass is at least $1/4-(2/3)(2\rho)^3/3>1/5$, since $\rho<26/1000$. On the transition annulus $|x|\le\sin t\le t$. The right side of (3) is at most
$$
 \frac{2}{3\rho^2}\int_\rho^{2\rho} t^4\,dt=\frac{62}{15}\rho^3<5\rho^3.
$$
Consequently $\lambda_2(B_a)-3<25\rho^3<200a^3<a/7$, using $200(13/1000)^2<1/7$. Equation (1) proves the asserted reversal.

## 4. A uniform first-order upper bound

On an arbitrary domain let $v$ be a normalized positive first eigenfunction, let $X$ denote the ambient position vector, and set $m=\int Xv^2\,d\mu$. The weak eigenvalue equation gives the ground-state identity
$$
 E(vh)=a\|vh\|_2^2+\int v^2|\nabla h|^2\,d\mu
$$
for a smooth multiplier $h$. Each component of $v(X-m)$ is orthogonal to $v$. Summing their variational inequalities yields
$$
 \lambda_2\le a+\frac{n}{1-|m|^2}.                                \tag{4}
$$
Here $\sum_i|\nabla X_i|^2=n$ and $1-|m|^2>0$. Testing the equation for $v$ against $X_i v$ and integrating the mixed term on the sphere gives
$$
 (a-n/2)m=\int X|\nabla v|^2\,d\mu.
$$
These operations are valid for zero extensions by approximation in $H^1$, including for arbitrary open domains. Thus $|m|\le a/(n/2-a)$ when $a<n/2$. In particular for small $a$, (4) gives $\lambda_2\le n+a+O_n(a^2)$, uniformly in the domain. On the signed-permutation domains $m=0$ by invariance of the normalized positive ground state, giving $\lambda_2\le n+a$.

## 5. Matching the linear coefficient in every dimension

On $\Omega_r$, $a\to0$. For example cut the constant off at each hole, rising from zero at $r$ to one at $\sqrt r$ linearly in $\log t$. Each transition costs at most
$$
 \frac{C_n}{|\log r|^2}\int_r^{\sqrt r}t^{n-3}\,dt=o(1)
$$
for all $n\ge2$, and the functions converge to one in $L^2$. These cutoffs also allow removing the finitely many punctures from a weak eigenfunction equation by testing with a smooth function times the cutoffs.

For small $r$ we can choose a real normalized **odd** second eigenfunction $u$ under $X\mapsto-X$. To see this, the ground state $v$ is even. By Poincaré, $\|v-1\|_2^2\le 2a/n$. A normalized even second eigenfunction would have squared mean at most $2a/n$ by orthogonality to $v$. Its linear projection is zero, giving energy at least $2(n+1)(1-2a/n)>n+a$ for small $a$, contradicting (4). Inversion preserves the eigenspace, proving the assertion.

Use Section 2 with this $u$, so $0<\delta=\lambda_2-n\le a$. In fact
$$
 \|w\|_2^2=o(\delta).
$$
For any sequence $r\downarrow0$, the remainders of the decomposition $u=\ell+w$, divided by $\sqrt\delta$, are bounded in $H^1(S^n)$. Here it is $u$ that is extended by zero before subtracting the global linear harmonic. Take a subsequence weakly converging in $H^1$ and strongly in $L^2$ by compactness. Away from the signed axes,
$$
 (-\Delta-n)(w/\sqrt\delta)=\sqrt\delta\,u
$$
in the weak sense on each fixed compactly supported test for sufficiently small $r$. The limit thus solves the homogeneous equation there. The cutoffs above approximate every smooth test in $H^1$, so the limit solves it on the entire sphere. Its orthogonality to the linear harmonics forces it to vanish. Every subsequence has such a sublimit, proving the estimate.

Now $E(w)=\delta+o(\delta)$ and $L=1-o(1)$. Keeping the middle bound in (2) instead of the rough factor six yields $a\le(1+o(1))\delta$. Together with the upper bound this proves $\lambda_2(\Omega_r)=n+a+o(a)$. The family realizes every sufficiently small positive $a$. Indeed $a(r)$ is strictly increasing by strict domain monotonicity, and continuous at each positive small $r$ by smooth radial changes of variables in disjoint collars of the boundaries. The maps and their inverses approach the identity in $C^1$, so the Rayleigh quotients compare by factors tending to one. This and (4) give the stated supremum asymptotic.

## 6. A single cap in every dimension

Use distance $t$ from the missing pole, radial probability density $p(t)=\sin^{n-1}(t)/\int_0^\pi\sin^{n-1}s\,ds$, omitted radius $\rho$ and normalized radial cap ground state $v$. For $t>\rho$ the radial equation and regularity at the far pole give
$$
 p(t)v'(t)=a\int_t^\pi p(s)v(s)\,ds .
$$
As $a\downarrow0$, $\rho\to0$ by cap monotonicity. On $[\eta,\pi]$ for fixed $0<\eta<\pi/2$ and $\rho<\eta$, the gradient energy away from the missing pole is $O_{n,\eta}(a^2)$. Indeed $p(t)v'(t)^2$ is bounded by $a^2\int_t^\pi p(s)\,ds/p(t)$ by Cauchy-Schwarz. The ratio is bounded on $[\eta,\pi/2]$ and at most $\pi-t$ on $[\pi/2,\pi)$ by monotonicity there.

For any transverse coordinate $x$, $xv$ is orthogonal to the first eigenfunction. Its squared norm tends to $1/(n+1)$ by the same Poincaré estimate as above. In the dimension-$n$ version of (3) we obtain
$$
 0\le\lambda_2(B_a)-n
 \le \frac{\int x^2|\nabla v|^2\,d\mu}{\|xv\|_2^2}
 \le \frac{\eta^2 a+O_{n,\eta}(a^2)}{\|xv\|_2^2}.
$$
The lower bound is domain monotonicity relative to the whole sphere. First take $a\downarrow0$, then $\eta\downarrow0$. This proves $n+o(a)$ and completes the comparison.
