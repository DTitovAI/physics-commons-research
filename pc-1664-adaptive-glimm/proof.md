# Localization of the initial discrepancy for Glimm–Lax solutions

**Denis Titov (Independent researcher)** · [PC-1664](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1664) · Partial result

## 1. Result and inputs

Consider a $C^4$ flux near $d$ with two distinct real characteristic speeds and both fields genuinely nonlinear there. Use the class $\mathrm{GL}(\epsilon)$ of [Cheng, Faile and Krupa (CFK)](https://arxiv.org/pdf/2601.01349), Section 1.1, with its fixed constants in (1.4)–(1.5), local strong initial trace and entropy inequalities. Use the locally $L^1$ continuous representatives. At positive time these follow from the local uniform BV bounds away from zero and the equation (or the positive-time semigroup). The smallness in what follows can depend on the exponent.

Fix $0<\beta<1$. For sufficiently small $\epsilon>0$, the following holds. On each finite observation window $[-R,R]\times[0,T]$ fix a compact interval $I$ containing $[-R,R]$ plus a buffer specified below. Write $B(x,r)=(x-r,x+r)$ and
$$
 E_f(x,r)=\inf_b \left(\fint_{B(x,r)} |f-b|^2\right)^{1/2}.
$$
The infimum is over whole-line small-BV reference data for CFK Theorem 1.4. To be concrete, take step functions equal to $d$ off a bounded interval, with total variation plus sup distance from $d$ at most a fixed $\delta_*$ chosen below. These references include every sufficiently close constant on any given finite interval by using two remote jumps. Equivalently for a weaker result one may just take RMS oscillation about the average. All norms of vector values are Euclidean, with fixed equivalence constants absorbed.

**Theorem.** If $u,v\in\mathrm{GL}(\epsilon)$ start from $f,h$, then
$$
 \sup_{0\le t\le T}\int_{-R}^R |u(t)-v(t)|\,dx
 \ \le\ C_T\inf_{\mathcal B}\sum_{B(x,r)\in\mathcal B}
 r^{1-\beta}\left(2 E_f(x,r)+
 \left(\fint_{B(x,r)} |h-f|^2\right)^{1/2}\right).                 \tag{1}
$$
Here $\mathcal B$ runs over finite families of balls of radii at most one whose **concentric halves** cover $I$. The same inequality holds for countable covers by compactness. Constants can depend on the system, exponent and class bounds. There is also a local measure conclusion in Section 2.

In particular the evolution is unique and continuous **at** $f$, uniformly on bounded time intervals in local $L^1$, against arbitrary perturbations in the small class, if on every compact interval
$$
 \liminf_{r\downarrow0} r^{-\beta} E_f(x,r)=0
 \quad\text{except on a set of zero }\mathcal H^{1-\beta}\text{ measure}.       \tag{2}
$$
The scales in (2) may have arbitrarily large gaps and depend on $x$. [An example](example.md) has infinite variation and no positive fractional Sobolev regularity on any open interval. It even fails every algebraic single-scale approximation by BV data on every such interval.

We use the following estimates from the [journal version of CFK](https://pmc.ncbi.nlm.nih.gov/articles/PMC13503483/).

* By CFK Proposition 2.1, including the equality with the original solution after restarting, for any $\gamma>0$ the local $L^1$ forward estimate starting at time $\tau\in(0,1]$ costs at most $C_\gamma\tau^{-\gamma}$ on a unit cone up to time one. Use the proposition on a fixed spatial interval of radius one and a time horizon of one. The domain is $D(\tau)$ in that paper, containing both slices. This estimate builds on [Bressan, Marconi and Vaidya](https://arxiv.org/pdf/2505.00420), in particular their Sections 6–7.
* By CFK Theorem 1.4, at time $0<s\le r$ the integral of $|u(s)-S_s b|$ on $B(x,Lr)$ is bounded by $C_L\sqrt r$ times the $L^2$ distance of $f,b$ on $B(x,(L+c)r)$, for fixed $L>0$. Here $S$ is the small-BV semigroup and $c$ can be chosen common to both estimates. Apply the theorem on the translated and rescaled unit cone, or directly with radius $Lr$ and horizon $r$. The same reference works for $v$. To avoid any convention about whether the BV norm includes an integral, translate the reference state to zero. On scaling to unit time truncate the reference to the constant state outside the input interval of radius $L+c$. Its full BV norm plus amplitude in these coordinates is at most $(4+2(L+c))\delta_*$. Choose $\delta_*\le\delta_0/(4+2(L+c))$ using the fixed $L=1+H$ below. One can use CFK directly on the scaled cone with this reference. Only its agreement on the input interval matters because its evolution cancels in the triangle inequality.

The first estimate uses $\gamma=\beta/2$. Take the minimum of the smallness thresholds required by the two estimates, reducing it to allow the constant comparisons above. Simultaneous scaling of space and time about time zero and spatial translation preserve the class, including the term $L/t$ in its variation bound. No uniform estimate as $\gamma\downarrow0$ is needed.

## 2. Returning mass to the initial line

Write $D_s=|u(s)-v(s)|$. For a given $t\in(0,T]$ start with the measure $\nu_0=\mathbf1_{[-R,R]}D_t\,dx$. Set $t_j=t q^{-j}$ where $q\ge2$ will be fixed. Write $A=1+c$. On the time-$t_j$ line partition space into half-open cells $J$ of length $2t_j$ and let $J^*$ have the same centre and radius $A t_j$. The first estimate on the scale $t_j$, with starting time $1/q$, gives
$$
 \int_J D_{t_j}\le C_\gamma q^\gamma \int_{J^*}D_{t_{j+1}}.       \tag{3}
$$
At most $N=\lceil A\rceil+2$ enlarged cells cover one point. Choose $q$ so that $N C_\gamma q^\gamma\le q^\beta$.

Suppose $\nu_j\le q^{j\beta}D_{t_j}\,dx$. For each $J$ send $\nu_j(J)$ to $J^*$ proportionally to $D_{t_{j+1}}\,dx$ there. A zero denominator forces zero mass by (3). Sum these positive measures to obtain $\nu_{j+1}$. It has the same mass and is dominated by $q^{(j+1)\beta}D_{t_{j+1}}\,dx$, by (3) and the overlap bound. This is a comparison construction. It does not assert that the actual error satisfies a scalar conservation law.

Each transfer has displacement at most $(A+1)t_j$. Thus from level $j$ onwards the total displacement is bounded by $H t_j$, $H=2(A+1)$. The measures are supported in $I=[-R-HT,R+HT]$ and converge weakly to a positive measure $\nu$ there. Indeed the integrals of every Lipschitz test are Cauchy by summing the displacement bound times the common mass. That mass is exactly the observed discrepancy. For any open ball,
$$
 \nu(B(x,r))\le \nu_j(B(x,r+Ht_j)).
$$
This follows by testing each finite transfer and using the open-set inequality under weak convergence.

For $0<r\le1$ take the first $j$ with $t_j\le r$. Then $q^{j\beta}\le (\max(1,qT)/r)^\beta$, also if $j=0$. Hence
$$
 \nu(B(x,r))\le C_T r^{-\beta}\int_{B(x,(1+H)r)}D_{t_j}.
$$
By the second input and the triangle inequality through $S_{t_j}b$, the right side is at most
$$
 C_T r^{1-\beta}\left(2 E_f(x,Dr)+
       \left(\fint_{B(x,Dr)} |h-f|^2\right)^{1/2}\right),\qquad D=1+H+c.      \tag{4}
$$
For (1), use (4) with $r=\rho/(2D)$ on each of a bounded number (depending only on $D$) of balls covering $B(x,\rho/2)$, all centred in that interval. Each enlarged ball lies inside $B(x,\rho)$. One reference can be used on the entire larger ball, with the normalization cost at most $\sqrt2$. This gives
$$
 \nu(B(x,\rho/2))\le C_T \rho^{1-\beta}
 \left(2E_f(x,\rho)+\left(\fint_{B(x,\rho)}|h-f|^2\right)^{1/2}\right).        \tag{5}
$$

Summing gives (1). At $t=0$ the same bound follows directly from Cauchy–Schwarz and $\rho\le1$. Thus (1) is uniform in the observation time; its auxiliary measure can depend on that time.

## 3. Consequences

When $h=f$, (5) first implies $\nu(B(x,r))\le C_T r^{1-\beta}$ for small $r$ by taking $b=d$. In particular every set of zero $\mathcal H^{1-\beta}$ measure has zero mass. Also, if (2) holds at $x$, then $\liminf_{r\downarrow0}\nu(B(x,r))/(2r)=0$. A nonzero finite positive measure cannot have this property at almost every point for itself. For completeness, for any $\lambda>0$ cover the set of such points in $I$ by arbitrarily small intervals with mass below $\lambda$ times their length. On the line use the bounded-overlap covering theorem (or use the finite cover argument below on compact subsets). Their total mass can be made arbitrarily small. Hence **a nonzero discrepancy requires a positive measure concentrated on points that are bad at every sufficiently small radius**, with a possibly point-dependent lower constant, and obeying the growth bound above.

Here is the direct quantitative argument that also gives continuity. Cover the exceptional set in $I$ by half-balls of radii $\rho_i/2$ with $\sum \rho_i^{1-\beta}<\lambda$. The cost for $f$ is $O(\lambda)$. The complement in $I$ is compact. At each remaining point take a radius $\rho\le1$ with $E_f(x,\rho)<\lambda\rho^\beta$. Take a finite subcover by half-balls and delete redundant members. On the line a minimal finite cover by open intervals has overlap at most two: in any triple through one point the two extreme endpoints already span the union. The sum of the selected radii is at most $2(|I|+2)$ because each half-ball has length $\rho$. Their cost is again $O_I(\lambda)$. Compactness now allows a finite subcover of the combined family. With that family fixed, convergence $h\to f$ locally in $L^1$ in the bounded class makes the perturbation term vanish on every ball. Send $\lambda$ to zero. This proves both claims and requires no regularity or common scale schedule on the perturbing data.

A convenient variant uses local regularity exponents. If every point outside the exceptional set has some sequence of radii with RMS oscillation $O_x(r^\alpha)$ for some $\alpha>\beta$, then (2) holds. Even the exponent and sequence can vary from point to point. For data smooth away from a closed set of Hausdorff dimension strictly less than $1-\beta$, no control of derivative growth towards that set is required.

### What the criterion leaves open

Lebesgue differentiation gives no power rate and is silent on a null set that could carry the entire measure in (5). Neither the existence of that measure as a necessary condition nor the compactness argument proves that nonunique solutions exist. Conversely, positivity of a single fixed $\beta$ in this proof cannot be replaced by zero just by taking a limit. Both the allowed amplitude and the constants depend on it. The general rough-data question, restated by CFK in Section 1.6, remains outside this result.

## 4. Size of the continuity set

On the closed amplitude ball of measurable data modulo equality almost everywhere, with local $L^1$ topology, the points certified by zero covering cost in (1) with $h=f$ contain a dense $G_\delta$. In fact for each compact interval with integer endpoints and each positive integer $k$, require the cost on that interval to be less than $1/k$. This is open since any fixed finite family witnesses a strict inequality stable under local $L^1$ convergence with the common bound. Smooth bounded data in the ball meet every requirement by constant comparison on fine balls, and are dense by convolution. Intersect over all intervals and $k$. This topological consequence alone could also follow from common-scale approximations. The example supplies a different feature: even where every common scale fails, adaptive covers can have zero limiting cost.

For clarity, at such data even the **diameter** of the set of admissible evolutions of all nearby data tends to zero in each observation norm. Compare each to one evolution of the central datum and apply the triangle inequality. This does not require uniqueness of those nearby evolutions.
