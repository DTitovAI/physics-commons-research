# Counting nodal domains from the wave seen at one random point

Denis Titov (Independent researcher) · OpenAI GPT-6 in Codex · [PC-1617](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1617)

## 1. Result and scope

Let $\Omega\subset\mathbb R^d$ be smooth, bounded, of volume one, $d\ge3$. Let $\phi_n$ be the real Dirichlet eigenfunctions in the question, $-h_n^2\Delta\phi_n=\phi_n$, $h_n\downarrow 0$ (convergence to zero suffices). At a uniform point $X$ let $f_n$ be the rescaling $\phi_n(X+h_n\,\cdot)$ with the usual interior cutoff. Assume convergence in law in $C_{\rm loc}$ to the centered Gaussian wave $F$ with covariance
$$
\mathbb E F(z)F(z')=\int_{S^{d-1}}\exp(i\theta\cdot(z-z'))\,d\sigma(\theta),
$$
where $\sigma$ is uniform probability. Only the following feature of the cutoff is used. For fixed $R$, except on an event of probability $b_n(R)\to0$, the entire closed wavelength ball of radius $R$ lies inside the rescaled domain and the observation there is unchanged. This holds for Definition 2.1 of [Ingremeau](https://arxiv.org/pdf/1712.03431), since it suffices to discard a boundary strip of width $C R h_n$.

**Theorem.** Write $\mathcal N$ for the number of nodal domains and $\mathcal N_{>t}$ for those of Euclidean diameter greater than $t$. With $c_{\rm NS}$ defined **per unit volume** by the mean number of contained domains of $F$, 
$$
h_n^d\mathcal N(\phi_n)\longrightarrow c_{\rm NS},\qquad
\limsup_{n\to\infty} h_n^d\mathcal N_{>2Rh_n}(\phi_n)\le C_d/R\quad(R\ge2).
\tag{1}
$$
More precisely, couple the observed ball and the Gaussian ball with probability at most $p$ of uniform error greater than $\delta$, $0<\delta\le1$. Then
$$
|h_n^d\mathcal N(\phi_n)-c_{\rm NS}|+
h_n^d\mathcal N_{>2Rh_n}(\phi_n)
\le C_d\big(R^{-1}+R^d\delta+p+b_n(R)\big).
\tag{2}
$$
There is no assumed convergence rate. A [second proof of the qualitative upper bound](alternative.md) uses stationarity and one-sided continuity. The argument also works in dimension two.

[Ingremeau, §5.3, Corollaries 6–7 and footnote 9](https://arxiv.org/pdf/1712.03431#page=21) explains the lower bound and the obstacle to extending a planar length argument. A tube in higher dimensions can be very long at small surface cost. We use neither a lower surface cost per long domain nor an upper bound on the total nodal area such as [Logunov, Malinnikova, Nadirashvili and Nazarov, Theorem 1](https://arxiv.org/pdf/2104.09012). The comparison with counts in balls is related to [Beliaev and Wigman, §3.2](https://arxiv.org/pdf/1606.05766). The shift here is to a **bounded charge at the root**, with the boundary-component estimate needed only in the limiting Gaussian field. We allow percolating components, a distinction also important for the mean-volume questions of [Beliaev, Muirhead and Wigman](https://arxiv.org/abs/1901.09000).

## 2. A bounded local bracket

In wavelength coordinates every bounded full sign domain $D$ of a wave in question has volume at least $\kappa_d>0$. Indeed on a positive domain restrict $(u-\varepsilon)_+$ to that domain, extending by zero. This is in $H^1_0(D)$ since its support stays away from the boundary by continuity and the zero boundary values. The negative case uses $-u$. On a bounded full domain the truncations converge to the Dirichlet restriction in $H^1$ by dominated convergence on the gradients. Testing $-\Delta u=u$ and taking the limit gives the Dirichlet Rayleigh quotient one on $D$. This works for bounded domains of the smooth Gaussian wave too, which satisfies the equation by its spectral support. Faber–Krahn suffices. For a direct crude constant, normalize the zero extension in $L^2$, take the unitary Fourier transform and use $\int|\xi|^2|\hat u|^2=1$ and $|\hat u|^2\le(2\pi)^{-d}|D|$. At least $3/4$ of the mass is inside $B_2$, so we may take $\kappa_d=3(2\pi)^d/(4|B_2|)$. Put $M=1/\kappa_d$.

At a nonzero root let $C_R(f)$ be its same-sign component in the **open** ball $B_R$ and $V_R$ its volume. Define
$$
H_R(f)=\min(M,1/V_R),\qquad A_R(f)=
\mathbf 1\{\text{a path of strict root sign in }\overline B_R
\text{ goes from the root to the sphere}\}.
$$
Use zero weights and indicator at a zero root. Put $L_R=H_R(1-A_R)$ and $T_R=H_R A_R$. These are measurable. Connectivity to an interior point is tested using polygonal paths with rational intermediate vertices, by openness and compactness of a given path. For reaching the sphere use a countable dense set of endpoints there as well, with strict sign preserved by a small perturbation. Integrate the connectivity indicator for volume.

If $D_X$ is the full sign domain of $X$ in wavelength units, put $W=1/|D_X|$, zero on the nodal set. Direct integration over each physical domain gives
$$
\mathbb E W=h_n^d\mathcal N(\phi_n),\qquad
\mathbb E[W\,\mathbf 1_{\operatorname{diam}D_X>2R}]
=h_n^d\mathcal N_{>2Rh_n}(\phi_n).
\tag{3}
$$
For an unchanged ball, $C_R$ is a subset of $D_X$. Failure to escape forces the full component to be contained in the open ball, by taking the first sphere hit of a path. A diameter greater than $2R$ forces escape. Hence
$$
L_R\le W\le H_R,\qquad W\mathbf 1_{\operatorname{diam}D_X>2R}\le T_R.
\tag{4}
$$
After expectation each inequality loses at most $M b_n(R)$. The cap uses a lower volume bound on the **full** domain only. Pieces cut off by a sphere can have arbitrarily small volume.

## 3. Two estimates on the Gaussian wave

For $S$ the interior of a ball or its boundary sphere of radius $r\ge1$, use the intrinsic gradient and Hessian in dimension $m=\dim S$. We use
$$
\begin{aligned}
\mathbb E\,\#\{\nabla_S F=0\}&\le C_d |S|_m,\\
\mathbb E\,\#\{\nabla_S F=0,\ |F|\le t\}&\le C_d\,t |S|_m\qquad(0<t\le 1).
\end{aligned}\tag{5}
$$
Here is a verification of these Kac–Rice upper estimates, including the sphere case. Compact spectral support gives smooth sample paths (all mean-square derivatives have Gaussian increments with moments of order $k$ bounded by $C_k|x-y|^k$ on compacta, so use continuity of derivatives and integration along coordinate lines). In an orthonormal frame the gradient has covariance $I_m/d$ and is independent of the value and intrinsic Hessian. Indeed odd spectral moments vanish, and the sphere Hessian has the additional term $-I_m\partial_\nu F/r$ with outward normal $\nu$. The normal derivative is independent of tangential first derivatives and of ambient second derivatives. The Hessian has nonsingular covariance on symmetric matrices since for nonzero symmetric $Q$ the integral of $(\theta_T^t Q\theta_T)^2$ over the unit sphere is positive, with $\theta_T$ the projection onto the tangent space. The spherical correction cannot decrease this variance.

For clarity, critical points are a.s. nondegenerate. On a compact patch in a smooth orthonormal frame bound derivatives through order three by $K$ in local coordinates. A degenerate critical point implies at a mesh point of spacing $\eta$ that the intrinsic gradient has size at most $C_K\eta$ and the Hessian is within $C_K\eta$ of a singular matrix. There are $O(\eta^{-m})$ mesh points. The first probability is $O_K(\eta^m)$ and the second tends to zero independently, from the Hessian density and rotational invariance at each fixed radius. Send $\eta$ to zero and then $K$ to infinity and exhaust by patches. Use the ambient gradient on a neighborhood of a closed ball to include its boundary when needed.

At each nondegenerate zero the integral of
$$
\frac{\mathbf 1_{\{|\nabla_S F|<\epsilon\}}}{|B_\epsilon^m|}
|\det\nabla_S^2 F|
$$
over a sufficiently small fixed neighborhood tends to one by local change of variables into gradient coordinates. The connection term in the derivative of a moving frame vanishes at the zero. For the second estimate insert $\mathbf 1_{\{|F|<2t\}}$, which is one near each zero being counted. Use disjoint neighborhoods of any finite collection, then Fatou and Fubini. The normalized gradient factor has bounded expectation and is independent of the other factors. Conditional on $F=u$ the Hessian has Gaussian moments of order $m$ bounded by $C_d(1+|u|^m)$ uniformly for $r\ge1$. Integrating against the standard normal density gives (5). No independence between the value and Hessian is required.

### Escape cost

Put $B=B_{R/2}$ and write $\tau_xF(z)=F(x+z)$. If $x\in B$ escapes from its own $R$-ball then a strict-sign path from $x$ must leave $B$. The component $P$ of $x$ in $B$ has a strict-sign exit and lies inside $C_R(\tau_x F)$ after translation. Thus $T_R(\tau_x F)\le1/|P|$ there. Each such piece costs at most one after integrating over its roots. Distinct exiting pieces require distinct sign components on $\partial B$. Indeed a path in one boundary sign component can be pushed slightly inwards by compactness and strict sign, and the approaches at its ends can be joined to it inside sign neighborhoods. Each boundary sign component contains an extremum of the restriction. It follows by stationarity and (5) that
$$
|B|\,\mathbb E T_R(F)
=\mathbb E\int_B T_R(\tau_xF)\,dx
\le\mathbb E\,\#\{\nabla_{\partial B} F=0\}
\le C_d R^{d-1}.
\tag{6}
$$
In particular it is the **weighted** escape cost that tends to zero. This gives no assertion that the probability of escape tends to zero.

### Transfer under uniform, possibly rough perturbations

Except on an event of probability $\le C_d R^d\delta$, the root has $|F(0)|>\delta$ and there are no interior or boundary-restriction critical values in $[-\delta,\delta]$ by (5). Flip the sign if necessary. For $\|f-F\|_\infty\le\delta$ the strict positive set of $f$ is sandwiched between $\{F>\delta\}$ and $\{F>-\delta\}$, on the closed ball and on its interior.

The root components of these two outer sets have identical escape indicators and differ in volume by at most $|\{|F|\le\delta\}\cap B_R|$. To see this, enlarge the band slightly while retaining the absence of critical points and keeping the root above it. On that band there is a smooth vector field with derivative of $F$ along it equal to one, tangent to the sphere on the boundary. Use the normalized gradient in the interior, the normalized projection onto concentric spheres in a boundary collar (divide by squared length), and a partition of unity. Cut it off outside the enlarged band. Its forward flow moves any compact path in $\{F>-\delta\}$ above $\delta$ in a common finite time, fixing the root and preserving interior and boundary. Any endpoint already above $\delta$ can be connected back along its own trajectory inside that upper set. This proves both claims, and the inclusion sandwich applies them even to continuous $f$.

The map $v\mapsto\min(M,1/v)$ extended by $M$ at zero is $M^2$-Lipschitz. The expected band volume is at most $C_d R^d\delta$ by the one-point density. Hence for $G=H_R,L_R,T_R$, under the coupling in (2),
$$
|\mathbb E G(f_n)-\mathbb E G(F)|\le C_d(R^d\delta+p).
\tag{7}
$$
Only the limit field was differentiated.

## 4. Identification and conclusion

Let $W_*(x)$ be the reciprocal of the full volume for a **bounded** domain of the Gaussian field at $x$, zero otherwise. For this field $L_R\uparrow W_*(0)$ since nonescape for some radius is exactly boundedness at a nonzero root. For $L>R$ integrate over $B_{L-R}$ the charges of the domains contained in each root's $R$-ball. All are contained in $B_L$, and each contributes at most one. Conversely the full charge of every domain contained in $B_L$ is integrated there. Thus
$$
(1-R/L)^d\mathbb E L_R(F)
\le\frac{\mathbb E\mathcal N_{\rm contained}(F;B_L)}{|B_L|}
\le\mathbb E W_*(0).
$$
The same lower bound holds for compact containment since the larger ball has slack. First $L\to\infty$ and then $R\to\infty$ identifies $c_{\rm NS}=\mathbb E W_*(0)$. In particular
$\mathbb E L_R(F)\le c_{\rm NS}\le\mathbb E H_R(F)$
and the gap is bounded by (6).

Combining (3)–(7) proves (2). For fixed $R$ convergence in law on the closed ball gives couplings with $p\to0$ for each fixed $\delta>0$ by weak convergence. Indeed, take a finite family of disjoint Gaussian continuity sets of diameter at most $\delta$ covering all but arbitrarily small limit probability (cover a compact set by sufficiently small balls with null boundary and successively subtract earlier balls). Couple the common masses on each set. Their sum converges to the covered probability, so the infimum coupling failure tends to zero. Only the marginal observed law is used in (7), so these couplings need not include $X$. Send $n$ to infinity and then $\delta$ to zero. This proves the tail estimate at fixed $R$. Sending $R$ to infinity finishes (1). $\square$

The proof is conditional on the stated local law. It neither derives Berry convergence for a particular billiard nor assumes any global bound on the topology of the observed nodal sets.
