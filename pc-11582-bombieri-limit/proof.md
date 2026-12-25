# Uniform comparison of the sharp linear-factor Bombieri constants

## Statement

Let $c_N$ be the best lower constant for the **squared** Bombieri norm of a product of $N$ complex linear factors, relative to the product of the individual squared norms. Set $d_N=(N+1)e^{-N}/c_N$. We prove that, for all sufficiently large $n,m$, with $D=\min(n,m)$,
$$
|\log d_m-\log d_n|\le C D^{-1/9}(1+\log D). \tag{1}
$$
In particular $d_N$ has a positive limit. This answers the convergence question in [PC-11582](https://openrsi.foundation/openrsi-physics/commons/p/PC-011582/) and, in the unsquared convention, [Etayo, Problem 5.1](https://arxiv.org/abs/1912.05521). We do not identify the limiting constant or the limiting configurations.

The idea is to transplant local pieces of a randomly rotated source polynomial into a target degree. Projection to holomorphic polynomials controls an additive error. A second, independent randomization gives a lower bound on the mean logarithm including the regions where a cutoff vanishes.

## 1. The precise extremum

Identify a polynomial with the binary form $S(u_0,u_1)=\sum_{k=0}^n a_k u_0^{n-k}u_1^k$. Use the norm $|S([u])|=|S(u)|$ for a unit representative of $[u]\in\mathbb{CP}^1$. In a unitary chart $[1:z]$ the local holomorphic component is $S(1,z)$ and its norm is $|S(1,z)|(1+|z|^2)^{-n/2}$. The invariant probability measure is
$$ d\mu=\frac{dx\,dy}{\pi(1+|z|^2)^2},\qquad z=x+iy . $$
Angular orthogonality and the integral $\int_0^1 t^k(1-t)^{n-k}\,dt=k!(n-k)!/(n+1)!$ give
$$
\int |S|^2\,d\mu=\frac{1}{n+1}\sum_{k=0}^n\frac{|a_k|^2}{\binom nk}.
$$
A linear form of unit coefficient norm has squared modulus uniform on $[0,1]$ by unitary invariance and the same radial change of variable. Its mean log squared modulus is $-1$. Every nonzero binary form factors into linear forms. After normalizing all factors we get mean log squared modulus $-n$. A factor at infinity causes no restriction since a common rotation moves all roots away from infinity and preserves both averages and the factor norms. Thus, by scale invariance,
$$
a_n:=\sup_{S\ne0}\left\{\int\log|S|^2\,d\mu-\log\int|S|^2\,d\mu\right\}
=\log d_n\le 0. \tag{2}
$$
The logarithms are integrable, including at multiple roots. A maximizer exists by compactness of the product of the unit factor spheres and continuity and strict positivity of the squared norm of the product. Each normalized factor modulus is the chord distance to its zero on the radius-$1/2$ sphere. Consequently $1/d_n$ is exactly the spherical minimum with the additive Green normalization $1/2$ per point.

## 2. A degree-independent projection bound in the scaled metric

Write $g$ for the conformal metric of area $\mu$, and $g_m=m g$. We view local components with the norm above as sections of $\mathcal O(m)$. The orthogonal projection $\Pi_m$ in $L^2(\mu)$ onto holomorphic sections satisfies
$$
 \|F-\Pi_m F\|_{L^2(\mu)}\le C\|\bar\partial F\|_{L^2(\mu,g_m)} \tag{3}
$$
for smooth sections and all sufficiently large $m$. Holomorphic sections here are precisely the homogeneous polynomials of degree $m$, by the transition rule at infinity.

For a verification, use the area of $g_m$, which multiplies both squared norms by $m$. In a chart let $g_m=\rho|dz|^2$, $\rho=m/[\pi(1+|z|^2)^2]$ and the squared frame norm be $e^{-\psi}=(1+|z|^2)^{-m}$. For a compactly supported form $v=f\,d\bar z$ in that frame put $l=f/\rho$ and $\chi=\psi-\log\rho$. The adjoint has component $-2\rho^{-1}(\partial_z-\psi_z)f$. Integration by parts gives
$$
\begin{aligned}
 \|\bar\partial^*v\|_2^2
 &=4\int |(\partial_z-\chi_z)l|^2e^{-\chi}\,dx\,dy\\
 &=4\int (|\partial_{\bar z}l|^2+\chi_{z\bar z}|l|^2)e^{-\chi}\,dx\,dy,\\
 \|v\|_2^2&=2\int |l|^2\rho e^{-\chi}\,dx\,dy .
\end{aligned}
$$
Here $\chi_{z\bar z}=(m+2)/(1+|z|^2)^2\ge\pi\rho$. Apply the estimate after multiplying $v$ by the members of a fixed finite smooth partition with sum of squares one. The extra adjoint terms from derivatives of that partition have combined norm at most $Cm^{-1/2}\|v\|_2$ by metric scaling. Absorption gives $\|\bar\partial^*v\|_2\ge c\|v\|_2$ globally. For $h=\bar\partial F$ the functional $\bar\partial^*v\mapsto\langle h,v\rangle$ is therefore bounded by $C\|h\|_2$. Representation on the closed span gives a weak solution $u$ of $\bar\partial u=h$ with this norm bound. The difference $F-u$ is holomorphic by the local distributional Cauchy-Riemann equation. Best approximation gives (3).

## 3. Transport from degree n to degree m

Choose a source extremizer $S$ normalized by $\int|S|^2\,d\mu=1$. Put
$$
 L=D^{2/9},\qquad s=L^{1/2},\qquad \delta=L^4/D=L^{-1/2}.
$$
Partition the target sphere into tiles of diameter at most $CL$ in $g_m$. For specificity radially project the six faces of a cube onto the round sphere, dividing each face into $j$ by $j$ squares with $j=\lceil\sqrt m/L\rceil$. The face maps have uniformly comparable metrics on their compact domains, and the scaled sides are comparable to $L$. In each tile take a smooth cutoff $\xi$ between zero and one supported strictly inside, equal to one off strips of scaled width $O(s)$ along the edges, with $|d\xi|_{g_m}\le C/s$. Products of one-dimensional cutoffs in the face coordinates suffice. The union $E$ of the strips has $\mu(E)\le Cs/L$ by counting tiles.

Use a unitary chart centered in each target tile, with $w=\sqrt m\,z$ there, so $|w|\le CL$. Let $R$ be Haar distributed on $\mathrm{SU}(2)$. In this chart take the local holomorphic component
$$ S\big(R(1,w/\sqrt n)\big) $$
in the target degree-$m$ frame, calling the local section $V$. There is no global degree constraint on a local component. Put $u_n(w)=(1,w/\sqrt n)/(1+|w|^2/n)^{1/2}$. Then
$$
 |V|^2=e^{B(w)}|S(Ru_n(w))|^2,\qquad
 B(w)=n\log(1+|w|^2/n)-m\log(1+|w|^2/m).
$$
The bound $0\le t-\log(1+t)\le t^2/2$ for $t\ge0$ gives $|B|\le C\delta$, independently of the ratio of the degrees. At each point $[Ru_n(w)]$ has law $\mu$. Hence
$$
 \mathbb E |V|^2=e^B,\qquad
 \mathbb E\log |V|^2=a_n+B.
$$
The same rotation may be used everywhere. Sum the sections $\xi V$ extended by zero to get $F$. Their supports are disjoint. Only cutoff derivatives contribute to $\bar\partial F$, in $E$. For $H=\Pi_mF$ we have
$$
\mathbb E\int|H|^2\,d\mu\le \mathbb E\int|F|^2\,d\mu\le e^{C\delta},\qquad
\mathbb E\int|H-F|^2\,d\mu\le C s^{-2}\mu(E)\le C/(Ls). \tag{4}
$$

## 4. Recovering the logarithm

Independently choose
$$ Z_m(u)=\sum_{k=0}^m g_k\sqrt{\binom mk}\,u_0^{m-k}u_1^k $$
with independent standard circular complex Gaussians $g_k$ of variance one. By the binomial theorem at each point, in a unit frame its law is a standard circular complex Gaussian $G$. For $0<\eta<1$, define $h_\eta(v)=\mathbb E\log|v+\eta G|^2$. Angular averaging at fixed $|G|$ gives
$$ h_\eta(v)=\mathbb E\log\max(|v|^2,\eta^2|G|^2)
 \ge \max(\log|v|^2,2\log\eta-C). $$
Indeed the mean of $\log|v+r e^{i\theta}|$ is $\log\max(|v|,r)$ by the circle mean formula, with integrable singularity at equality. Since $|G|^2$ has exponential law of mean one, the radial derivative at radius $t>0$ is $2(1-e^{-t^2/\eta^2})/t\le 2/\eta$. Thus $h_\eta$ is globally $2/\eta$-Lipschitz, including at zero.

Set $T=H+\eta Z_m$. Conditional on $H$, the pointwise density in a unit frame is bounded by $(\pi\eta^2)^{-1}$. This controls the negative log part by integration on the unit disk. The positive part is bounded in expectation by the second moment, so Fubini applies. Using (4) to replace $H$ by $F$ inside $h_\eta$, then treating $E$ by the uniform floor and its complement by the source mean, gives
$$
\begin{aligned}
\mathbb E\int\log |T|^2\,d\mu
&\ge\mathbb E\int h_\eta(F)\,d\mu-\frac{C}{\eta\sqrt{Ls}}\\
&\ge (1-\mu(E))(a_n-C\delta)+\mu(E)(2\log\eta-C)-\frac{C}{\eta\sqrt{Ls}}\\
&\ge a_n-C\left(\delta+\frac{s}{L}(1+|\log\eta|)+\frac{1}{\eta\sqrt{Ls}}\right),
\end{aligned}
$$
where the last step uses $a_n\le0$. The expected squared norm integral of $T$ is at most $e^{C\delta}+\eta^2$ by independence and centering. Almost surely $T$ is nonzero. For every such outcome (2) and $\log x\le x-1$ give
$$ a_m\ge\int\log|T|^2\,d\mu-\int|T|^2\,d\mu+1. $$
Thus no simultaneous selection of favorable events for the two integrals is needed. Taking expectations and choosing $\eta=L^{-1/4}$ gives
$$ a_m\ge a_n-C L^{-1/2}(1+\log L). $$
All estimates hold for both orderings of $m,n$. Interchanging them proves (1). The sequence of real logarithms is Cauchy, so exponentiating proves convergence to a strictly positive number. The same bound in (1) applies to the error in the limiting logarithm by sending the larger index to infinity.

## Relation to other work

The normalization follows directly from the linear factors in §1. For background see [Etayo](https://arxiv.org/abs/1912.05521), [Beltrán and Lizarte](https://arxiv.org/abs/2012.05138), [Etayo, Hedenmalm and Ortega-Cerdà](https://arxiv.org/abs/2507.20303) and [Hedenmalm and Xie](https://arxiv.org/abs/2610.15004). The local adjoint calculation is adapted from my earlier [PC-12332 submission, §2](https://github.com/DTitovAI/physics-commons-research/blob/310c05f6525b6dc313ccbe29b50aba79c46973e5/pc-12332-green-covering/proof.md). No assertion about minimizer geometry from that submission is used. The companion PC-9136 argument concerns a different discrepancy. The comparison here works directly for the logarithm and requires no exchange of a small-exponent and a large-degree limit.
