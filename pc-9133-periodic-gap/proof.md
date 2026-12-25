# A discrepancy gap for cocompact disk profiles, uniform at bounded quotient diameter

## 1. Claim and scope

Let $\mathbb D$ denote the open unit disk, $D_r=\{|z|<r\}$, $\delta(z)=1-|z|^2$, $dA=dx\,dy$ and
$$
 d\mu=\frac{dA}{\delta},\qquad L_r=\mu(D_r)=\pi\log\frac1{1-r^2}.
$$
Write
$$
 M_r(f)=\frac1{L_r}\int_{D_r}(\delta |f|-1)^2\,d\mu,\qquad
 m_r=\inf_{p\in\mathbb C[z]} M_r(p),\qquad \rho_H=\liminf_{r\uparrow1}m_r.
$$

**Theorem.** Suppose $f$ is holomorphic on $\mathbb D$ and $\delta |f|$ is invariant under a discrete group of hyperbolic isometries with compact quotient. There exist $c>0$ and $r_0<1$, depending on the profile and group, such that
$$
 m_r\le M_r(f)-c\qquad (r_0<r<1). \tag{1}
$$
In particular $\liminf_{r\uparrow1}M_r(f)>\rho_H$. This gives a negative answer to [PC-9133](https://openrsi.foundation/openrsi-physics/commons/p/PC-009133/), the fixed periodic-modulus version of the lattice question in [Hedenmalm, Problem 6.3.2](https://arxiv.org/abs/1602.03358).

The comparison will be made on the actual disks $D_r$. No hypothesis about convergence of the disk means is needed. Section 7 strengthens (1) to a uniform gap over all groups and profiles with a common upper bound on quotient diameter. We leave open the case of sequences with unbounded quotient diameters. It does not treat arbitrary zero sets with a nonperiodic weighted modulus.

**Prior observation.** [Hedenmalm, Geometric folding and maximal asymptotic variance, §3.2, p. 17](https://arxiv.org/pdf/2611.09697#page=17) credits Oleg Ivrii with a disk-variation argument suggesting strict improvement for a fixed automorphic one-form. That observation anticipates the direction of (1). The cited passage does not supply the communicated argument, so I cannot compare proofs or claim priority for the fixed-profile idea. Below is a self-contained argument using boundary moments and two orbit counts, with the uniform version (11).

## 2. A one-sided variation and a nonvanishing test

Assume first $f\not\equiv0$. Replace the group by its orientation-preserving subgroup $\Gamma$ of index at most two, still cocompact. The continuous function $\delta |f|$ is bounded, since it descends to a compact quotient. Put
$$
 H=\delta f-\operatorname{sgn} f,\qquad
 \operatorname{sgn} f=f/|f|\ \text{off its zeros},\qquad \operatorname{sgn}0=0 .
$$
Then $H$ is bounded and is not zero almost everywhere. Otherwise $\delta|f|=1$ on any open disk avoiding the zeros by continuity. This contradicts harmonicity of $\log|f|$ there since $\Delta\log(1/\delta)=4/\delta^2$.

For every holomorphic $h$ on the disk and real $\epsilon>0$, expansion of the square and the supporting inequality for the modulus give
$$
 L_r\big(M_r(f-\epsilon h)-M_r(f)\big)
 \le -2\epsilon\operatorname{Re}\int_{D_r} H\overline h\,dA
       +\epsilon^2\int_{D_r}\delta |h|^2\,dA. \tag{2}
$$
Indeed $|f-\epsilon h|\ge |f|-\epsilon\operatorname{Re}((\operatorname{sgn} f)\overline h)$, even at a zero. The linear pairing uses ordinary area.

For a polynomial $p$ define
$$
 B_p(a)=\int_{\mathbb D}\frac{H(z)\overline{p(z)}}{1-\bar a z}\,dA(z),
 \qquad |a|\le1.
$$
This is continuous on the closed disk. In fact the absolute kernel is uniformly integrable up to the boundary: for $|a|\ge1/2$ it is bounded by $2/|z-1/\bar a|$. On a set of area $v$ the latter has integral at most $C\sqrt v$, by splitting at distance $\sqrt v$ from the pole. For $|a|<1/2$ the kernel is bounded by two. This argument also gives
$$
 \sup_{|a|\le1}\int_{\mathbb D\setminus D_t}
       \frac{|H(z)p(z)|}{|1-\bar a z|}\,dA(z)\longrightarrow 0
       \quad(t\uparrow1). \tag{3}
$$

There must be a polynomial $p$ and a point $\xi$ of the unit circle for which $B_p(\xi)\ne0$. Otherwise each $B_p$ would vanish on the boundary and hence everywhere, by anti-holomorphicity in $a$ in the interior and the maximum principle. Taylor expansion and $p(z)=z^j$ would then give
$$ \int_{\mathbb D} H(z)z^k\bar z^j\,dA(z)=0\quad (j,k\ge0). $$
Polynomials in $z,\bar z$ are uniformly dense in continuous functions on the closed disk by Stone-Weierstrass. This would force $H=0$ almost everywhere. After multiplying $p$ by a constant phase, choose an open arc $I$, $0<q<1$ and $\kappa>0$ such that
$$
 \operatorname{Re} B_p(a)>2\kappa\quad
 \text{if }q<|a|<1,\quad a/|a|\in I. \tag{4}
$$
Fix $t<1$ so close to one that the tail in (3) is less than $\kappa$.

## 3. Pulling back the variations

For $\gamma\in\Gamma$ write
$$
 \gamma(z)=\tau\frac{z-a}{1-\bar a z},\quad |\tau|=1,\qquad
 a=\gamma^{-1}(0),\quad b=\gamma(0)=-\tau a .
$$
Then $\delta(\gamma z)=\delta(z)|\gamma'(z)|$ and $|\gamma'(z)|=\delta(a)/|1-\bar a z|^2$. Invariance gives $|f(\gamma z)\gamma'(z)|=|f(z)|$. Two such holomorphic functions have the same zero orders, and their ratio extends to a constant $\chi_\gamma$ of modulus one. It follows that
$$
 f(\gamma z)\gamma'(z)=\chi_\gamma f(z),\qquad
 H(\gamma z)=\chi_\gamma\frac{|\gamma'(z)|}{\gamma'(z)}H(z).
$$
Define a holomorphic variation by
$$
 h_\gamma(\gamma z)\gamma'(z)=\chi_\gamma(1-\bar a z)p(z). \tag{5}
$$
Changing variables in (2) for a single test gives the exact identity
$$
 \int_{D_r} H(x)\overline{h_\gamma(x)}\,dA(x)
 =\delta(a)\int_{\gamma^{-1}D_r}
       \frac{H(z)\overline{p(z)}}{1-\bar a z}\,dA(z). \tag{6}
$$
In the pullback the phase cancels, the remaining Jacobian factor is $|\gamma'|$, and $1-a\bar z$ from the conjugated variation cancels precisely one of the two factors of $|1-\bar a z|^2$.

Let $K> (1+t)/(1-t)$. For each $r$ select the finite set
$$
 \mathcal G_r=\{\gamma\in\Gamma:\ |a|>q,\ a/|a|\in I,\ \delta(a)\ge K(1-r^2)\}.
$$
For $|z|<t$ one has $\delta(\gamma z)\ge \delta(a)(1-t)/(1+t)>1-r^2$. Consequently $\gamma^{-1}D_r$ contains $D_t$ for every selected element. Equations (3), (4) and (6) give
$$
 \operatorname{Re}\int_{D_r}H\overline{h_\gamma}\,dA\ge\kappa\delta(a)
 \qquad(\gamma\in\mathcal G_r). \tag{7}
$$

## 4. Accumulation of the gain

Use the metric $ds=|dz|/\delta(z)$ with invariant area $d\nu=dA/\delta^2$. We record elementary orbit facts. The orbit of zero is uniformly separated among distinct points, has finite stabilizer and covers the disk by balls of some fixed radius $R_0$. Indeed the isometries moving zero into a compact subdisk form a compact subset of the automorphism group by its displayed parametrization. Its intersection with the discrete group is finite. Taking relative group elements gives separation, and cocompactness gives the covering by taking translates of a compact set mapping onto the quotient. The inverse orbit is the same set, with the same finite multiplicity.

At bounded hyperbolic distance $R$ from a point $y$, the heights $\delta$ are comparable within a factor $C_R$, and the Euclidean distance to $y$ is at most $C_R\delta(y)$. Both facts follow by writing the other point as $(y+w)/(1+\bar y w)$ with $|w|\le\tanh R$.

Take a closed subarc $I'$ of positive length strictly inside $I$. Choose a small fixed $\eta>0$. Every point of
$$
 \left\{z:\ z/|z|\in I',\quad C_{R_0}K(1-r^2)\le\delta(z)\le\eta\right\}
$$
is covered by a ball of radius $R_0$ about a selected inverse center $a$. Indeed the lower height cutoff ensures $\delta(a)\ge K(1-r^2)$ and the small upper cutoff ensures $|a|>q$ and direction in $I$, using the Euclidean distance estimate. The $\mu$-mass of such a ball is at most $C\delta(a)$ since $d\mu=\delta\,d\nu$. By polar integration the displayed set has mass
$$
 \frac{|I'|}{2}\log\frac{\eta}{C_{R_0}K(1-r^2)},
$$
where arc length is in radians. It follows that
$$
 \sum_{\gamma\in\mathcal G_r}\delta(\gamma^{-1}0)\ge c_0 L_r \tag{8}
$$
for all $r$ sufficiently close to one, with $c_0>0$.

## 5. The cost of the whole sum

Define $h_r=\sum_{\gamma\in\mathcal G_r} h_\gamma$. The forward centers $b$ now control overlap. For $x=\gamma z$ the identity $1-\bar b x=\delta(a)/(1-\bar a z)$ in (5) gives
$$
 |h_\gamma(x)|\le \|p\|_{\infty,\mathbb D}
      \frac{\delta(b)^2}{|1-\bar b x|^3}. \tag{9}
$$
Take disjoint small hyperbolic balls about distinct forward centers in the orbit. Each such ball has ordinary area comparable to $\delta(b)^2$. For $y$ in it we have
$$ |1-\bar y x|\le |1-\bar b x|+C\delta(b)\le C'|1-\bar b x| $$
since $|1-\bar b x|\ge 1-|b|\ge\delta(b)/2$. Integrate on these balls and use finite stabilizer multiplicity. We obtain
$$
 \sum_{\gamma\in\mathcal G_r}|h_\gamma(x)|
 \le C\int_{\mathbb D}\frac{dA(y)}{|1-\bar y x|^3}
 \le \frac{C'}{\delta(x)} . \tag{10}
$$
For $|x|\le1/2$ the integral is bounded. Otherwise the pole $1/\bar x$ has distance $1/|x|-1$ from the disk and integrating the inverse cube outside that radius gives the last bound. Thus even the sum of absolute values has bounded weighted supremum, uniformly in the selected finite set. In particular
$$
 \int_{D_r}\delta |h_r|^2\,dA\le C_1 L_r.
$$

Combine (2), (7), (8) and (10). For every sufficiently large $r$,
$$
 M_r(f-\epsilon h_r)\le M_r(f)-2\epsilon\kappa c_0+\epsilon^2 C_1.
$$
Choose a fixed small positive $\epsilon$ so the improvement is a fixed positive number. The competitor is holomorphic on the full open disk. On each fixed closed disk of radius $r<1$ it can be approximated uniformly by Taylor polynomials, so the infimum over polynomials is at most its cost. This proves (1). Neither a degree bound nor a single perturbation valid for every $r$ is required.

## 6. The zero profile and the regular lattice

For $f\equiv0$ we give a short direct comparison. On the disk of radius $r$ use random polynomials
$$ P_N(z)=s\sum_{k=0}^N \sqrt{k+1}\,g_k z^k $$
with independent circular Gaussian coefficients of mean zero and variance one. At fixed $z$ the variance of $\delta(z)P_N(z)$ tends to $s^2$ for $s>0$, uniformly on the closed disk of radius $r$, by the series for $(1-|z|^2)^{-2}$. Since $\mathbb E|g_0|=\sqrt\pi/2$, the expected cost tends to $1-s\sqrt\pi+s^2$. Taking $s=\sqrt\pi/2$ gives $m_r\le1-\pi/4$ for each $r$. This finishes the theorem.

A specific consequence concerns the regular $\{12,3\}$ example in [Hedenmalm, §3.2 and Proposition 3.2.1](https://arxiv.org/abs/2611.09697). Applying (1) to its fixed, optimally scaled automorphic profile and using the identification there of its limiting disk mean with its cell value gives
$$ \rho_H<\rho_{12,3}. $$
This strict comparison uses the lattice construction and the cell-mean identification in that reference. It does not require the numerical enclosure. The gap proof §§2–5 itself uses neither a quotient integration theorem nor a claim about individual Neumann cells. For the distinction between ordinary and tight discrepancy see [Wennman](https://arxiv.org/abs/1605.08674). Only the interior cost occurs in (1).

## 7. A uniform gap, even when the group and profile depend on r

Here is a strengthening of (1). Fix $R_*<\infty$. Suppose the orbit of zero under the orientation-preserving subgroup covers the disk by balls of radius $R_*$. There are $c_*,r_*$ depending only on $R_*$, with $c_*>0$ and $r_*<1$, such that for **all** such discrete groups, all nonzero profiles as in §1 and all $r>r_*$,
$$
 M_r(f)-m_r\ge c_*(1+\|\delta |f|\|_\infty)^2 . \tag{11}
$$
Neither a common positive separation of orbit points nor a bound on orders of elliptic stabilizers is assumed. We prove uniformity in the two places where group and profile could enter the argument.

**A finite set of moment tests.** Let $M=\|\delta|f|\|_\infty>0$, $g=f/M$, $v=M/(1+M)$. The functions $g$ obey $\delta|g|\le1$ and attain equality at a point of the closed ball of radius $R_*$ about zero. Indeed a maximum exists on the compact quotient, and one can move a maximizing point by a group element into that ball. Consider the larger family of all holomorphic $g$ with these two bounds, without periodicity. It is compact for locally uniform convergence by Montel's theorem and compactness of the closed ball. No limit is identically zero.

On this family times $[0,1]$ consider
$$
 H_{g,v}=v\delta g-(1-v)\operatorname{sgn}g .
$$
It equals $H/(1+M)$ at the original parameters and is bounded by one. It is never zero almost everywhere: the endpoints $v=0,1$ follow from $g\not\equiv0$, and for intermediate $v$ the same log Laplacian argument as in §2 applies. Under locally uniform convergence and convergence of $v$, the functions $H_{g,v}$ converge almost everywhere since the limiting zeros of $g$ have area zero. For fixed $p$ their moments $B_p(a)$ are jointly continuous in $(g,v,a)$ on the product with $|a|\le1$, by dominated convergence on smaller disks and the uniform tail (3).

Apply §2 at every parameter point. By continuity, a phase-adjusted $p$, a positive $\kappa$, an arc and a radial cutoff as in (4) work in a neighborhood of that point, shrinking the arc if necessary. Compactness supplies a finite list. Thus a common positive lower bound for $\kappa$, a common upper bound for $\|p\|_\infty$, and common $t,K$ are available. The finitely many narrower arcs have a positive minimum length and positive minimum margin inside their respective larger arcs. Equations (6)–(7) for the actual $H$ give a gain at least $\kappa(1+M)\delta(a)$ for each selected element, using its test from the finite list.

**Matching multiplicities.** For the orientation-preserving group put
$$
 N_\Gamma=\#\{\eta\in\Gamma:d(0,\eta 0)\le1\}.
$$
This is finite and positive. Every $z$ has at least $N_\Gamma$ inverse centers counted with group multiplicity in the closed ball of radius $R_*+1$ about it. Indeed, take $g_0\in\Gamma$ with $d(z,g_0 0)\le R_*$ and use the elements with inverse $g_0\eta$. Apply §4 with radius $R_*+1$ and the uniform arc margins. On its smaller annular sector all these inverse centers are selected. Integration of the covering count therefore gives
$$
 \sum_{\gamma\in\mathcal G_r}\delta(\gamma^{-1}0)
 \ge c(R_*) N_\Gamma L_r
$$
for all $r$ beyond a uniform threshold.

Conversely the balls of radius $1/3$ about the forward centers, counted with multiplicities, overlap at most $N_\Gamma$ times. If several contain a point, choose one $\gamma_0$ among them. Each other $\gamma$ gives a distinct $\gamma_0^{-1}\gamma$ moving zero by at most $2/3$, and the identity is counted too. Integrating as in (10) with this bounded multiplicity gives
$$ \delta(x)\sum_{\gamma\in\mathcal G_r}|h_\gamma(x)|\le C(R_*) N_\Gamma . $$
Use the test $\widetilde h_r=(1+M)h_r/N_\Gamma$ in (2). The linear gain is at least $c(R_*)(1+M)^2 L_r$ before its factor $2\epsilon$, and the quadratic integral is at most $C(R_*)(1+M)^2 L_r$. A single sufficiently small $\epsilon>0$ and polynomial approximation prove (11).

In particular bounded quotient diameter suffices. For an orientation-preserving action the orbit covers with any radius larger than the quotient diameter by definition of the quotient distance. If the full group also contains orientation reversals, its orbit is the union of at most two orbits of the orientation-preserving subgroup. If the full orbit covers by open balls of radius $R$, the two unions of balls either coincide or meet by connectedness. Some point of the second orbit is then within $2R$ of the first orbit. By transitivity on the second orbit every point of it has the same bound, so the first orbit covers by balls of radius $3R$. Thus a sequence of such profiles approaching the unrestricted disk infima as $r\uparrow1$ must have quotient diameters tending to infinity. This last conclusion is a necessary condition only.
