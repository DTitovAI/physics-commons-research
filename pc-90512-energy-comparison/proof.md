# A dimension-independent lower bound for the increase of geodesic Riesz energy above its minimum

Denis Titov · Independent researcher · PC-90512

## 1. Claim

Use $\mathbb{RP}^m,\mathbb{CP}^m,\mathbb{HP}^m$ with $m\ge2$, or $\mathbb{OP}^2$, of real dimension $D$, with invariant probability $\sigma$ and **intrinsic** distance $\theta$ of diameter $\pi/2$. For $0<v<D$ write
$$
E_v(\mu)=\iint\theta^{-v}\,d\mu\,d\mu-\iint\theta^{-v}\,d\sigma\,d\sigma ,
\quad
H_v(\mu)=\iint(\sin\theta)^{-v}\,d\mu\,d\mu-\iint(\sin\theta)^{-v}\,d\sigma\,d\sigma .
$$

**Theorem.** Suppose $0<s<t<D$ and $E_s\ge0$ on all probability measures. Then for every probability measure,
$$
\boxed{\quad E_t(\mu)\ \ge\
\frac{t}{s}\pi^{s-t} E_s(\mu)
+\frac{t-s}{(t+2)\sqrt{2}\,(t+2)^{t/2}}H_t(\mu).\quad}
\tag{1}
$$
Here $H_t$ is nonnegative and vanishes only at $\sigma$. Infinite energy is interpreted in the extended sense. The comparison with the chordal form on the right measures deviations from uniformity. The two exponents in the premise and conclusion of the question refer to the same intrinsic distance.

The qualitative answer to [the question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90512) is already affirmative by [Daniel Duncan, Theorem 1 and Lemma 1](https://zenodo.org/records/24961652). The contribution here is (1), with explicit constants independent of harmonic degree and dimension. We give a real-variable proof. No sharpness of the constants is asserted.

## 2. Positive coefficient expansions from the two endpoints

With $x=\cos^2\theta$, set $r=\arccos(2x-1)=2\theta$. Use the linear functional
$$
D_j(F)=\int_0^1 F(x)P_j^{(\alpha,\beta)}(2x-1)x^\beta(1-x)^\alpha\,dx ,
$$
where $\alpha=D/2-1$ and $\beta=-1/2,0,1,3$ in the stated order. For $j\ge1$ constants drop out. By Rodrigues' formula,
$$
D_j(x^n)=\binom nj\int_0^1 x^{n+\beta}(1-x)^{j+\alpha}\,dx,\quad
D_j((1-x)^n)=(-1)^j\binom nj\int_0^1 x^{j+\beta}(1-x)^{n+\alpha}\,dx
\tag{2}
$$
for $n\ge j$, and both are zero below $j$.

For $u>0$,
$$
e^{-ur}\sinh(\pi u)=
\cosh(u(\pi-r))-e^{-\pi u}\cosh(ur).
$$
The first hyperbolic cosine equals $\cosh(2u\arcsin\sqrt{x})$, with the second obtained by reflection. Its constant term is 1. Its series coefficients $p_n$ satisfy
$$
p_{n+1}=\frac{n^2+u^2}{(n+1)(n+1/2)}p_n .
$$
This follows by substituting in $x(1-x)y''+(1/2-x)y'-u^2y=0$. The series converges up to $x=1$ by positivity and the finite limiting value. Euler's product for $\sinh$ gives, for $n\ge1$,
$$
\frac{p_n(u)}{\sinh(\pi u)}
=c_n\,u\,q_n(u),\qquad
c_n=\frac{\Gamma(n)^2}{\pi\,n!\,(1/2)_n},\qquad
q_n(u)=\prod_{k=n}^\infty (1+u^2/k^2)^{-1}.
\tag{3}
$$
Here $(a)_n$ is the rising factorial. Thus, up to an additive constant independent of $x$,
$$
\theta^{-v}=\sum_{n\ge1}\ell_n(v)x^n-\sum_{n\ge1}b_n(v)(1-x)^n ,
\quad
\binom{\ell_n(v)}{b_n(v)}
=\frac{2^v c_n}{\Gamma(v)}
\int_0^\infty u^v q_n(u)\binom{1}{e^{-\pi u}}\,du .
\tag{4}
$$

For clarity, the constant integrated in (4) comes from $(1-e^{-\pi u})/\sinh(\pi u)$ in the Laplace integral for $(r/2)^{-v}$. It is integrable against $u^{v-1}du$. The reflected series before integration is bounded by $e^{-\pi u}\tanh(\pi u/2)$, also integrable with that weight. The ascending series is bounded by $e^{-ur}$ plus that reflected bound. The singularity at $x=1$ is integrable in $D_j$ since $v<2\alpha+2$. Tonelli on the positive sums, followed by boundedness of each fixed Jacobi polynomial, justifies every separation.

Consequently write $D_j(\theta^{-v})=L_j(v)-(-1)^j R_j(v)$, where $L_j$ and $R_j$ are the sums of $\ell_n$ and $b_n$ against the respective **positive** factors in (2).

## 3. A quantitative separation of the two moments

Put $\delta=t-s$,
$$
a=\frac ts\pi^{-\delta},\qquad A=\frac ts(2/\pi)^\delta,\qquad B=A\frac{t+2}{s+2}.
$$
For every $n\ge1$ we have
$$
\ell_n(t)\ge B\ell_n(s),\qquad a b_n(s)\le b_n(t)\le A b_n(s).
\tag{5}
$$

For positive densities $w_1,w_0$, an increasing ratio $w_1/w_0$ increases the normalized moment of $u^\delta$. This is the nonnegative covariance of two increasing functions under the normalized $w_0$ law, proved by integrating their paired differences. For a decreasing ratio the inequality reverses.

For the first comparison use $w_1=u^s q_n(u)$, $w_0=u^s(1+\pi u)e^{-\pi u}$. The quotient $q_n/q_1$ is an increasing product (constant for $n=1$). For $y=\pi u$,
$$
\frac{q_1(u)e^{\pi u}}{1+\pi u}=\frac{2y}{(1+y)(1-e^{-2y})}
$$
increases since $e^{2y}>1+2y+2y^2$. The reference integral at exponent $s$ is $\Gamma(s+1)(s+2)/\pi^{s+1}$. Taking its ratio at $t$ and $s$ and including $2^\delta\Gamma(s)/\Gamma(t)$ gives $B$.

For the reflected comparison $u^s q_n e^{-\pi u}$ has decreasing ratio against $u^s e^{-\pi u}$ and increasing ratio against $u^s e^{-2\pi u}$ by the same identity. Their gamma integrals give $A$ and $a$. All moments used here are finite since $q_n$ is $q_1$ times a polynomial for fixed $n$.

Summation gives (5) also with $L_j,R_j$. For even $j$,
$$
D_j(\theta^{-t})\ge A D_j(\theta^{-s})+(1-A/B)L_j(t).
$$
For odd $j$, both terms add and the same inequality holds with $a$ in place of the first $A$, keeping $1-A/B$ unchanged. In even degree use $D_j(\theta^{-s})\ge0$ from the premise (Section 5) to replace $A$ by $a$. Thus in both cases
$$
D_j(\theta^{-t})\ge aD_j(\theta^{-s})+\frac{t-s}{t+2}L_j(t).
\tag{6}
$$

## 4. Uniform comparison with a chordal form

Use $\log(1+u^2/k^2)\le u^2/k^2$ and
$\sum_{k=n}^\infty k^{-2}\le\int_{n-1/2}^\infty z^{-2}\,dz$ by convexity. Hence $q_n(u)\ge e^{-u^2/(n-1/2)}$. The coefficients of $(\sin\theta)^{-t}=(1-x)^{-t/2}$ are $(t/2)_n/n!$. Evaluating the Gaussian moment in (4) and using gamma duplication gives
$$
\frac{\ell_n(t)}{(t/2)_n/n!}\ \ge\
\frac{(n-1/2)^{(t+1)/2}\Gamma(n)^2}
     {\Gamma(n+1/2)\Gamma(n+t/2)}
\ \ge\ \frac{1}{\sqrt{2}(t+2)^{t/2}} .
\tag{7}
$$
For the last inequality, $\Gamma(n+1/2)/\Gamma(n)\le\sqrt n$ by Cauchy–Schwarz. Also $\Gamma(n+t/2)/\Gamma(n)\le(n+t/2)^{t/2}$ by integrating $\psi(y)\le\log y$, Jensen's inequality for the log of a gamma variable. Use $(n-1/2)/n\ge1/2$ and $(n-1/2)/(n+t/2)\ge1/(t+2)$. Applying (2) to the ascending series yields the comparison in every degree $j\ge1$, with strict positivity for the chordal coefficient. This use of coefficients avoids any subtraction of divergent endpoint values.

## 5. From harmonics to all probability measures

We recall the relevant part of the [two-point homogeneous space expansion of Bilyk and Grabner](https://arxiv.org/abs/2410.22104). For the stated distance normalization, the zonal polynomials are the Jacobi polynomials in $\cos 2\theta$ used above. Radial integration gives a positive constant times the weight in $D_j$. The integral operator of an integrable zonal kernel is bounded on $L^2(\sigma)$ by the uniform bound on its absolute row integrals. By the addition formula its eigenvalue on the degree-$j$ harmonic subspace is a positive multiple of $D_j$, the same multiple for every kernel. The harmonic subspaces exhaust $L^2$. A negative degree-$j$ eigenvalue for $j>0$ is impossible under the premise, by perturbing density 1 by a small real bounded harmonic. Conversely the nonnegative coefficients in (6)–(7) give (1) on bounded densities by orthogonality. The constant modes cancel in all three differences.

If $I_t(\mu)$ is finite, replace each point by normalized volume on its $\epsilon$-ball. These are bounded densities after averaging. For original separation $d>4\epsilon$ the two-ball average of $\theta^{-t}$ is bounded by $2^t d^{-t}$. For $0<d\le4\epsilon$ it is at most $C\epsilon^{-t}\le C4^t d^{-t}$ by local volume growth, integrating over a ball of radius $6\epsilon$. The same domination up to constants applies to both other kernels by $\sin\theta\ge2\theta/\pi$ and compactness. The diagonal has zero mass and dominated convergence proves (1). Infinite $I_t$ makes the inequality automatic. Finally each individual squared harmonic projection contributes a strictly positive multiple to the chordal gap for smooth densities. Keeping one projection and passing to the same limit proves that equality $H_t=0$ annihilates every nonconstant harmonic moment. Their span together with constants is uniformly dense in continuous functions, for example by heat smoothing on the compact space followed by spectral truncation. Thus $\mu=\sigma$. This completes the proof.

## 6. Sphere convention

The body of the question lists projective spaces. For a round sphere of dimension $D\ge1$ with distance scaled to diameter $\pi/2$, put $\alpha=\beta=D/2-1$ and use the usual polar angle $2\theta$. The two positive integrals in (2) then agree and $\ell_n(v)>b_n(v)$, so the premise holds automatically for $0<s<t<D$. The same estimate (1) follows. This observation does not extend the result to arbitrary changes of metric.
