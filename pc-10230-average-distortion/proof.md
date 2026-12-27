# Information dimensions from two transverse distortion budgets

**PC-10230 · Partial result.** Sufficient conditions only, for the separated full-branch $C^2$ horseshoes in §1. All four partial derivative norms on each branch in boundary coordinates must be below $1/3$. We require the segment conorm bounds, escape and both mean log distortion budgets (1). Typicality and more general maps remain open.

Under these assumptions the three volume-conditioned measures obey
$$
        D_S=s+d_u,\qquad D_U=u+d_s,\qquad
        D_\Lambda=d_u+d_s=D_S+D_U-(u+s).
$$
Here $u,s$ are the unstable and stable dimensions of the phase space and $d_u,d_s$ are the dimensions of the corresponding conditionals of the *same* equilibrium state. We give explicit hypotheses below. They include open sets of smooth maps in every dimension greater than two, with nonlinear coupling allowed. Both log budgets allow equality. No enlargement of the class beyond classical pointwise bunching is claimed. No ambient genericity or necessity assertion is made.

## 1. Hypotheses

Take a $C^2$ diffeomorphism on a smooth manifold without boundary and a compact coordinate box $Q=X\times Y$ of dimensions $u,s\ge1$, with $M=u+s$. Use Euclidean norms in each factor and their maximum on the product. Use smooth positive volume on the box, normalized. Sections 2–5 allow the weak limits assumed in the question. Section 7 proves their existence as well. Condition on staying in $Q$ through time $n$, and observe at $0,n$ and $\lfloor an\rfloor$, $0<a<1$.

The one-step graph inside $Q\times Q$ is exactly a union of $k\ge2$ full branches parametrized by $(x',y)\in X\times Y$,
$$
 x=g_e(x',y),\qquad y'=h_e(x',y),\qquad 1\le e\le k.
$$
The functions extend smoothly ($C^2$ suffices) across the box. The compact ranges of the $g_e$ lie in the interior of $X$ and are pairwise separated. Require the analogous property of the $h_e$ in $Y$. All four partial derivative norms on branch $e$ are bounded by $0<c_e<1/3$. Put $\theta_e=c_e/(1-c_e)$ and $\Theta=\max\theta_e<1/2$.

For every straight segment in the parameter box (including a point), the averages of $g_{e,x'}$ and $h_{e,y}$ along it have least singular values at least
$$
       (1+c_e)b_e^u,\qquad (1+c_e)b_e^s
$$
respectively, with $b_e^u,b_e^s>0$. This secant assumption is easy to check by a uniform distance from an invertible matrix. We can take both $b_e$ at most $\theta_e$. For a simple sufficient escape check take $\sum_e\theta_e^u<1$ where the superscript on $\theta$ denotes a power. One may instead assume negative pressure in Section 3.

Here is the final test. For each $j=u,s$ require
$$
     \sum_e \nu[e]\log(\theta_e^2/b_e^j)\le 0.                     \tag{1}
$$
The weights are the equilibrium frequencies of the inverse unstable Jacobian potential defined in Section 3, specified by the map alone. In particular, testing $\theta_e^2\le\min(b_e^u,b_e^s)$ on each branch dispenses with equilibrium computations. Strict tests with margins and persistent crossings are open in $C^2$. Section 6 compares conservative certificates. Its derivative cocycle is strictly bunched.

## 2. Boundary coordinates and secants

For a word $e_0\ldots e_{n-1}$ fix $y_0=y$ and $x_n=t$. The equations of Section 1 simultaneously update all remaining coordinates with Lipschitz constant at most $2\max c_e<1$. There is exactly one solution, smooth in these data by inversion of identity minus a contraction derivative. This works on infinite intervals with the corresponding remaining boundary conditions, by completeness of the sup metric.

Use subscripts $i$ for constants on the current branch. Consider two solutions sharing $y_0$ and the first $n$ labels. Write $d_i$ for their $x$ difference. Starting with $V_0=0$, their $y$ difference equals $V_i d_i$, and
$$
 d_i=A_i d_{i+1},\quad
 A_i=(I-G_y V_i)^{-1}G_x,\quad V_{i+1}=H_x+H_yV_i A_i.          \tag{2}
$$
Capital letters with subscripts are partial derivatives averaged along the segment between the two parameter pairs at this time. In particular $\|V_i\|\le1$ inductively, $\|A_i\|\le\theta_i$, $m(A_i)\ge b_i^u$ for least singular value $m$, and $\|V_{i+1}\|\le\theta_i$. For fixed partials the map on $V$ contracts by at most $\theta_i^2$. Indeed the difference of $V(I-G_yV)^{-1}G_x$ at $V,W$ is
$(I-VG_y)^{-1}(V-W)(I-G_yW)^{-1}G_x$.
All formulas hold also for derivatives, by taking point partials. Reversing time exchanges the factors, $g,h$ and the two $b$'s.

Thus changing $t$ alone moves the state at $i$ by at most $| \Delta t|\prod_{j=i}^{n-1}\theta_j$. Changing $y$ alone costs at most $|\Delta y|\prod_{j<i}\theta_j$. The infinite versions follow by truncation. A future $\alpha$ gives a graph $x=X_\alpha(y)$ and a past $\beta$ gives $y=Y_\beta(x)$, both of Lipschitz constant at most $\Theta$. Their intersection $\pi(\beta,\alpha)$ codes the full trapped set bijectively, with Hölder dependence in the symbolic metric. Forward and backward distances on the respective graphs contract exponentially. The tangent equations (2) and their reverse give invariant complementary cones with expansion at least $1/\Theta$ in the expanding coordinate. Equivalently, take the unique slopes from the infinite past and future by contraction in (2). They are transverse, invariant, and exponentially expanded in their respective time directions. This gives a single mixing hyperbolic basic set. The two types of graphs through it are plaques of its stable and unstable manifolds locally, by exponential tracking and the local stable manifold theorem. Locally on the coded set, agreement of all future (respectively past) symbols is equivalent to membership in the corresponding plaque, by the positive separations and local contraction.

## 3. Which measure occurs?

On the bi-infinite full shift let
$$
       \psi(\omega)=\log|\det A_0(\omega)|
$$
using point derivatives on the coded orbit and the unstable slope taken from the infinite past. The horizontal projection gives a volume convention on unstable tangent spaces, so this is the negative logarithm of the unstable expansion, up to a continuous coboundary for a change of volume. The potential is Hölder. For agreement on $[-m,m]$ compare slopes starting halfway back. Initial slope differences contract by $\Theta^2$ per step, and partials in the remaining steps differ by $O(\Theta^{\lfloor m/2\rfloor})$ by Section 2. Log determinants are uniformly Lipschitz on these bounded uniformly invertible matrices.

Write $\nu$ for the invariant Gibbs probability and $P$ for pressure. We use the finite mixing shift Gibbs theorem in the form of [Climenhaga and Thompson, Theorem C](https://arxiv.org/abs/1106.3575), taking every word good and only empty prefix and suffix obstructions. Specification is immediate and Hölder variations give the Bowen bound by summing the errors from the two ends. The measure is ergodic, is the unique equilibrium state and satisfies, on every word $w$ of length $n$,
$$
          \nu[w]\asymp \exp(S_n\psi(\omega)-nP),\qquad \omega\in[w].
$$
Here and below comparisons have constants independent of words and lengths. The full shift permits every concatenation. Applying this estimate to adjacent cylinders gives $\nu\asymp\nu^-\otimes\nu^+$ for its past and future marginals, by passage from cylinders to Borel sets.

On a finite surviving branch, change variables from $(x_0,y_0)$ to $(t,y)$. The volume density in these variables is comparable to
$$
       \prod_{i=0}^{n-1}|\det A_i^{\rm fin}| \asymp \exp S_n\psi(\omega).
$$
The first comparison follows by the triangular Jacobian using (2) with point partials and $V_0=0$. The chart is injective by determinism. For the second, extend the word arbitrarily. State differences at $i$ are at most $C(\Theta^i+\Theta^{n-i})$. The sum of the slope differences is bounded by a constant times one plus the sum of these errors, using the contraction in (2) with uniformly Lipschitz dependence on the partials. Taking logarithms proves bounded distortion. The survival volume is therefore comparable to $e^{nP}$, with $e^P\le\sum_e\theta_e^u$ by the determinant bound.

After normalization the law of $(w,t,y)$ is uniformly comparable to that obtained by drawing $\omega$ from $\nu$, retaining its word, and drawing $t,y$ independently uniformly. Under this reference law the initial state differs by $O(\Theta^n)$ from $(X_\alpha(y),y)$ and the final state by the same order from $(t,Y_{\beta_n}(t))$, where $\beta_n$ is the past at time $n$. At the middle time both boundary errors vanish. Shift invariance now gives, by testing continuous nonnegative functions,
$$
 \mu_S\asymp (X_\alpha(y),y)_*(\nu^+\otimes dy),\quad
 \mu_U\asymp(t,Y_\beta(t))_*(dt\otimes\nu^-),\quad
 \mu_\Lambda\asymp\pi_*\nu.                                      \tag{3}
$$
Lebesgue factors here are normalized. If the middle limit is invariant, ergodicity gives equality there. Comparability alone suffices for the dimensions.

## 4. Changing the slice at a typical center

Here is the metric step. A symbolic product alone would leave a possible change of transverse dimension. Fix futures $\alpha,\gamma$ with first difference at $n$. Compare their horizontal differences $d_i$ when started at common $y$ and $\widetilde d_i$ at common $\widetilde y$. Put $T_i=\prod_{j<i}\theta_j$ and $B_i=\prod_{j<i} b_j^u$, starting products at time zero. Each of the two orbits moves by at most $C T_i$ on changing slice, even beyond the common word using its own symbols. Partial averages in (2) therefore change by $O(T_i)$ for $i<n$, by the $C^2$ bound. The slope differences obey
$$
 E_0=0,\qquad E_{i+1}\le\theta_i^2 E_i+C T_i .
$$
Divide by $T_{i+1}$ and use $\min_e\theta_e>0$ to get $E_i\le C' T_i$. Consequently $\|\widetilde A_i-A_i\|\le C'' T_i$.

At time $n$ both separations are at least the strip distance $\delta>0$, and $|\widetilde d_n-d_n|\le C T_n$. Telescoping (2), using the tilded products on the left of each difference, gives
$$
 |\widetilde d_0-d_0|\le C T_n^2+C\sum_{i<n}T_i^2 |d_{i+1}|.
$$
But $|d_{i+1}|\le |d_0|/B_{i+1}$ and $|d_0|\ge\delta B_n$. Exchanging the slices as well yields
$$
 \max\left(\frac{|\widetilde d_0|}{|d_0|},\frac{|d_0|}{|\widetilde d_0|}\right)
 \le C\left(1+\sum_{i=0}^n T_i^2/B_i\right).                      \tag{4}
$$
All constants are independent of the second future and both slices. For $\nu^+$-almost every center $\alpha$, (1) and Birkhoff make the logarithm on the right $o(n)$. Indeed all sufficiently long prefix log products are at most $\varepsilon i$ for any $\varepsilon>0$. Also $|d_0|,|\widetilde d_0|\le C\Theta^n$, and small distances require long common words by separation. The ratios of logarithms of the two distances therefore tend uniformly to one as the second future approaches the first. Balls in one slice are squeezed between balls of radii $r^{1+\varepsilon}$ and $r^{1-\varepsilon}$ in the other for small $r$. This transfers a pointwise dimension at this center between *all* slices. The same argument applies backwards to pasts using $b^s$.

### 4.1. Bunching comparison

For background on holonomy estimates see [Pugh, Shub and Wilkinson](https://arxiv.org/abs/1112.2646) and [Brown, Theorem 2.2](https://arxiv.org/abs/1608.05886). Brown proves regularity of stable holonomy between suitable transversals under bunching and regularity hypotheses in a nonautonomous setting. Bi-Lipschitz holonomies transfer pointwise dimensions of corresponding measures by inclusions between balls with radii differing by a fixed factor. Thus this transfer in the uniformly bunched regime is classical. We give a direct computation on the local sets without appealing to a global extension of those foliations.

Write $S_e=Df|_{E^s}$ at a saddle point and $U_e=Df^{-1}|_{E^u}$ at its image. The product maximum norm identifies the unstable graph isometrically with its $x$ coordinate and the stable graph with its $y$ coordinate. Their slopes $V$ and $W'$ (the latter at the image) have norm at most $\Theta$ by the two graph recursions. In these coordinates
$$
 U_e=(I-G_y V)^{-1}G_x,\qquad S_e=(I-H_x W')^{-1}H_y .
$$
Both norms are at most $q_e=c_e/(1-c_e\Theta)<\theta_e$. Their respective conorms are at least $(1+c_e)b_e^j/(1+c_e\Theta)> b_e^j$ for $j=u,s$ since $m(B^{-1}D)\ge m(D)/\|B\|$. Under the branchwise test $\theta_e^2\le\min(b_e^s,b_e^u)$ the two strict ratios are
$$
 \frac{\|S_e\|\|U_e\|}{m(U_e)}<1,\qquad
 \frac{\|S_e\|\|U_e\|}{m(S_e)}<1 .
$$
Margins are uniform over finitely many branches. These ratios control contraction times the transverse condition number in the two time directions. The same improvement to $q_e$ works for the finite secants in (2), whose slope starts at zero, and for the reverse recursion controlling movement of a slice. In (4) one may replace the $\theta_i$ by $q_i$ and retain the old $b_i^j$. Indeed the slope recursion contracts in the slope variable by at most $q_i^2$ on the ball of radius $\Theta$, by (2). The resulting sum is bounded by a geometric series in the branchwise case.

With (1) alone the argument uses only sublinear log loss at almost every centre. It gives the dimension comparison from the selected bounds, including equality of a mean budget. It establishes no counterexample to derivative bunching or new general regularity theorem for holonomies. The invariant dimension identity alone leaves the endpoint laws to be identified.

## 5. From invariant conditionals to entropy slopes

By Proposition 2 and the Main Theorem of [Barreira, Pesin and Schmeling](https://arxiv.org/abs/math/9905205), the hyperbolic ergodic measure $\pi_*\nu$ has exact stable and unstable conditional dimensions $d_s,d_u$ and pointwise dimension $d_s+d_u$. The hypotheses follow from Sections 1–3. Fixing the past gives local unstable conditionals, up to restriction to plaques, comparable to $\nu^+$ by the bounded density on the symbolic product. Indeed one can subdivide by a fixed finite central word to use small plaques, which changes no local dimensions. Fixing the future works in reverse.

For a typical past and future let $(x,y)=\pi(\beta,\alpha)$ and $(x',y')=\pi(\beta,\gamma)$. The distance along the common unstable graph is comparable to $|x-x'|$. Since $|y-y'|\le\Theta |x-x'|$, the distance $|X_\alpha(y)-X_\gamma(y)|$ lies between $(1-\Theta^2)|x-x'|$ and $(1+\Theta^2)|x-x'|$. Thus the horizontal slice through this center has dimension $d_u$ there for the projected future probability. By Fubini and (4), for almost every future this holds for every $y$. Reverse time for $d_s$.

In the first law of (3), a ball of radius $r$ has mass bounded above and below by constant multiples of
$$
    r^s \nu^+\{\gamma: |X_\gamma(y)-X_\alpha(y)|<c r\}
$$
with possibly different fixed $c$ on the two sides. This follows by integrating in $y'$ and using the graph Lipschitz bound, including the uniform box volume bound at the boundary. The second law works the same way. This proves the three pointwise dimension assertions.

For clarity these give the requested grid entropies. For a compactly supported exact-dimensional probability of dimension $D$, take a set of mass $>1-\varepsilon$ on which $r^{D+\varepsilon}\le\mu B(x,r)\le r^{D-\varepsilon}$ uniformly for small $r$. Cells meeting this set have mass at most $(Cr)^{D-\varepsilon}$, giving the lower entropy slope after letting $\varepsilon$ decrease. A maximal $r$-separated subset has at most $(r/2)^{-D-\varepsilon}$ points by disjoint balls. Its covering meets $O(r^{-D-\varepsilon})$ cells. Split by membership of the good set, paying at most $\log 2$ plus at most $\varepsilon\log O(r^{-M})$ for the complement. This gives the upper slope. Adding the endpoint dimensions and subtracting $M$ proves the claim.

## 6. Conservative numerical bounds on a uniformly bunched example

On $[-1,1]^4$ in coordinates $(x,z;y,w)$ take the global diffeomorphism
$$
 (x,z;y,w)\mapsto(40(x^2-1/4)-y,20z;\ x,\eta(x)w).
$$
Use a smooth positive $\eta$ constant $0.0027$ on the positive crossing and $0.03$ on the negative crossing, also on small neighborhoods. The inverse first recovers $x$ from the third output. The two crossing coordinates are $x=\pm\sqrt{1/4+(x'+y)/40}$, $z=z'/20$, $y'=x$, $w'=\eta(x)w$. The absolute scalar derivatives of the square root lie between $1/44$ and $1/35$, with fixed sign per branch. Take $c_e=0.051$, $b_e^u=0.020$, $b_-^s=0.020$, $b_+^s=0.0025$. All derivative and separation tests are strict. Here $\theta=51/949$, and even the actual $w$ multiplier on the positive crossing is below $\theta^2$.

The horizontal inverse determinant is between $1/(45\cdot20)$ and $1/(34\cdot20)$ by (2) in the scalar base, since the slope has modulus at most one and the extra coordinates decouple on each crossing. Comparing the variational pressure with the fair Bernoulli measure gives
$$
 h_\nu\ge \log 2-\log(45/34)> H_2(0.9),
$$
where $H_2$ is binary entropy in nats. Since $h_\nu\le H_2(\nu[+])$, the positive frequency is below $0.9$. Now $\theta^{20}<(0.0025)^9(0.020)$ proves (1) strictly. This is a check of the averaged hypothesis without needing the exact frequencies.

The positive crossing fails the branchwise test only **with the displayed loose constants**. On a bounded two-sided orbit $z=w=0$ by forward and backward expansion respectively. Neither extra coordinate contributes to the stable or unstable conditional dimensions of the saddle. The smooth ambient endpoint factors contribute their fixed dimensions. In the scalar base the forward stable and backward unstable factors have moduli in $[1/45,1/34]$ by the two graph recursions with slope bounded by one. The extra factors are $\eta$ and $1/20$. Hence $\|S_e\|\le 0.03$, $\|U_e\|\le 1/20$, $m(S_e)\ge0.0027$ and $m(U_e)\ge1/45$. Their norm product is at most $0.0015$, strictly below both conorms on both branches. This example does not exhibit failure of pointwise bunching.

The crossings persist under small $C^2$ perturbations. Uniform implicit inversion in the horizontal coordinates extends each branch over the same compact parameter box. Interior margins and compactness exclude additional crossings (otherwise pass to a convergent sequence of extra graph points). The segment estimates persist by uniform derivative control. The potential changes uniformly by the contraction arguments for states and slopes. Equilibrium probabilities vary weakly continuously by uniqueness, continuity of pressure and upper semicontinuity of entropy on the finite full shift (entropy is an infimum of continuous normalized block entropies). Thus strict averaged tests persist, including for coupled perturbations. For any other $u,s\ge1$ simply add $u-1$ expanding coordinates with factor 20 and $s-1$ stable ones with factor $1/20$ to the scalar base, omitting the variable multiplier. The same $c$ and both $b=0.020$ work pointwise.

## Scope and references

[Sweet and Ott, Section II, equation (9)](https://arxiv.org/abs/nlin/0003014) discuss the intersection relation and more specific Lyapunov predictions. We prove the relation under the stated open-map hypotheses without identifying conditional dimensions with Kaplan–Yorke expressions. The invariant-measure product theorem by itself does not identify the volume-conditioned endpoint dimensions. The finite boundary Jacobian and the secant estimate (4) supply that connection. No prevalence claim for all smooth saddles, no converse to (1), and no assertion about existence of the stipulated limits outside the assumptions is needed.

## 7. Strengthening: the three limits exist for these branches

The question permits assuming existence. Here is a separate way to remove that assumption. We include the argument because comparability in (3) alone would allow oscillations.

Use a future-dependent version $\chi=\psi-U+U\circ\sigma$ of the potential. Take
$$
 U(z)=\sum_{j\ge0}\big(\psi(\sigma^j z)-\psi(\sigma^j\bar z)\big)
$$
where $\bar z$ replaces the negative coordinates by a fixed past. Exponential tails and splitting a common central block halfway give Hölder regularity. Subtract the sums for two paths sharing their future to check the claim. By the Ruelle theorem for the mixing full shift there is a strictly positive Hölder function $h$ for which
$$
       q(z)=e^{\chi(z)-P} h(z)/h(\sigma z)
$$
sums to one over predecessors of each future. When applied to $h$ only the future is read. For existence of the positive eigenfunction and eigenmeasure see [Coulon, Dal'Bo and Sambusetti, Appendix A, Theorem A.6](https://arxiv.org/abs/1709.07287). The eigenvalue is $e^P$ by comparing iterates on 1 with the partition sums, using summable variations. Multiplying the eigenmeasure by $h$ and normalizing gives a stationary future law with reverse transition probabilities $q$. Its natural extension is $\nu$ since word probabilities are comparable to the Gibbs weights by telescoping, and an invariant probability comparable to ergodic $\nu$ equals it.

For use below, the operator $Qv(x)=\sum_{\sigma y=x}q(y)v(y)$ takes continuous tests on futures uniformly to constants under iteration. Indeed powers on a Hölder test are equicontinuous by summable log variations paired along common prefixes. For real tests maxima decrease and minima increase. A uniform subsequential limit must retain both extrema under all further powers. If nonconstant, a cylinder below the maximum could be prepended to every future with a fixed positive probability, a contradiction. Use uniform approximation for continuous tests. This gives mixing of three separated observations as well. For future tests $f_1,f_2,f_3$ at $0,m,n$, integrate first $Q^m f_1$ times $f_2$ and then apply $Q^{n-m}$ to their product against $f_3$. Both gaps go to infinity. Approximation by finite cylinders and shifting all three times by a fixed number gives the two-sided version.

Now sample $z$ from $\nu$ and $t,y$ independently uniformly. Write $J_n$ for the finite density in Section 3 including the initial smooth volume factor and the box normalization. For any function of the finite orbit, integration against the unnormalized physical survivor law times $e^{-nP}$ is exactly integration under this sampling with weight
$$
   W_n=\frac{e^{-nP}J_n}{\prod_{i=0}^{n-1}q(\sigma^iz)} .
$$
Indeed, conditional on the future at time $n$, the denominator is the probability of selecting the word, and the physical integrand depends only on that word and $t,y$.

There are strictly positive continuous factors $L(z,y),R(\sigma^nz,t)$ with $W_n=L(z,y)R(\sigma^nz,t)+o(1)$ uniformly. To verify this, expand its log. Apart from the initial volume density, the $h,U$ terms telescope to boundary terms. The remaining sum consists of
$\log|\det A_i^{\rm fin}|-\psi(\sigma^i z)$.
For $i<n/2$ use instead a half-orbit with fixed $y$, the entire future of $z$, and initial slope zero. At $i$ the error is $O(\tau^{n-i})$ for some $\Theta<\tau<1$ by the state estimates and (2). For $i\ge n/2$ use the entire past up to $n$ with terminal $t$ and slopes from the infinite past. The error is $O(\tau^i)$ by the same forward slope contraction and the state errors $O(\Theta^i)$, including loss of the initial slope. On each half-orbit the log discrepancy from the bi-infinite orbit is bounded by $C\tau^j$ at distance $j$ from its finite boundary: this follows by summing (2) with input errors bounded by $C\Theta^j$, using distances to that boundary. Thus the two half sums extend to uniformly convergent series on the corresponding ends. The initial density tends uniformly to its value on the initial infinite graph. This proves the factorization.

Replace each endpoint and the middle state by its infinite approximation from Section 3. Mixing at the three times now yields the product of the left law tilted by $L$, the middle law $\pi_*\nu$ and the right law tilted by $R$, after normalizing the two tilts. The independent coordinates can be integrated first for product tests. The denominator tends to the product of two positive integrals. This proves joint weak convergence, and in particular existence of all three limits. This step did not use (1), which is needed here for the transverse dimension argument.
