# At the projective loss threshold for all POVMs in high dimension or at high visibility

Denis Titov · Independent researcher · Physics Commons PC-90342

## 1. Result

Let $d\ge2$, $1/2<p<1$, $k=d-1$, $u=1-p$ and $L=kp/u$. For every finite POVM $(E_i)$ consider the effects
$$
 \eta D_p(E_i),\qquad D_p(X)=pX+(1-p)\operatorname{tr}(X)I/d,
 \qquad (1-\eta)I
$$
with the last effect a separate loss outcome. The question asks for one parent, independent of the requested POVM. The responses may depend on the whole list.

**Theorem.** If $d=2$ or $L\ge 2^{18}$, the exact maximum common efficiency is
$$
                         \eta_*=d(1-p)^{d-1}.                        \tag{1}
$$
In particular this holds simultaneously for every visibility in the question once $d\ge 262145$. At every fixed $d$ it holds whenever $p\ge 262144/(262144+d-1)$ in the specified interval. The qubit result has no additional visibility restriction. It extends to arbitrary direct sums of blocks of size at most two in any dimension. The large-dimension estimate has deliberately loose constants.

The converse is [Sekatski, Eq. (16)](https://arxiv.org/abs/2304.08548), since rank-one projective measurements are allowed. Below we prove sufficiency. This leaves part of the high-visibility conjecture after Eq. (17) open. The proof makes no assumption on the number or separation of the outcomes.

The parent is the standard Haar measurement $d P_z\,d\mu(z)$, where $P_z=zz^*$ and $\mu$ is uniform probability on the complex unit sphere. Earlier threshold constructions use responses with one fixed weight on each cap or weight them by the local overlap. We allow the cap responses to change with the whole frame, reserving a share of the available probability and fitting each matrix moment **inside** that share.

## 2. A sufficient two-cap test

Write $C_i=\{z:|\langle e_i,z\rangle|^2\ge p\}$ for unit vectors $e_i$, $P_i=e_i e_i^*$ and $s_{ij}=|\langle e_i,e_j\rangle|^2$. An integral is against $\mu$ unless conditioned otherwise. For $L\ge 2^{18}$ we will prove that for any pair and any Hermitian $H$, with $g(z)=z^*Hz$,
$$
 \int_{C_i\cap C_j}|g|\ \le\ s_{ij}\int_{C_i}|g|.                  \tag{2}
$$
We first show why this condition suffices.

By spectral refinement it is enough to treat $E_i=a_iP_i$, $a_i>0$, $\sum a_iP_i=I$. Set
$$
 S(z)=\sum_{j:z\in C_j} a_j,\qquad
 b_i(z)=a_i{\bf1}_{C_i}(z)/S(z)
$$
with zero shares if $S=0$. If we can attain $\int r_i P_z=a_i\int_{C_i}P_z$ separately with $0\le r_i\le b_i$, then $\sum r_i\le1$. Use the remainder for loss. Indeed, the cap has mass $q=u^k$ and normalized first projector moment $D_p(P_i)$ by axial symmetry and the density $k(1-x)^{k-1}$ of $x=|\langle e_i,z\rangle|^2$. Its conditional mean is $p+u/d$. Multiplying the moment by $d$ gives exactly the target at (1).

For fixed $i$ the attainable matrices form a compact convex set by weak-star compactness in $L^\infty(\mu)$ and continuity of the finitely many integrals. Its support in direction $H$ is $\int b_i g_+$ with $g_+=\max(g,0)$. On $C_i$, $S>0$ and $1/S\ge 2-S$. Hence
$$
 \begin{aligned}
 \frac{1}{a_i}\int b_i g_+
 &\ge 2\int_{C_i}g_+ - \sum_j a_j\int_{C_i\cap C_j}g_+ \\
 &\ge 2\int_{C_i}g_+ - \left(\sum_j a_j s_{ij}\right)\int_{C_i}|g|
 =\int_{C_i}g .
 \end{aligned}
$$
The last equality uses the frame identity. Separation gives the required response, and a finite union of null sets can be removed simultaneously. Coarse-grain within each original effect. This proves the reduction, including repeated frame vectors.

## 3. Coordinates and mass estimates

Use $e_i$ as the first axis and put $e_j=\sqrt s\,e_i+\sqrt\delta\,e_\perp$ with $s=s_{ij}$ and $\delta=1-s$. Phases are harmless. For $s=1$ there is equality in (2) and for $s=0$ the intersection is empty. Below $0<s<1$. Work under the law conditioned on $C_i$, removing the common phase. Write
$$
 z=(\sqrt{x},\sqrt{u t}\,\xi),\quad
 x=1-ut,\quad y=k(1-t),\quad 0\le y\le k.
$$
Here $\xi$ is independently uniform on the complex unit sphere in dimension $k$, with $\xi_1$ in the $e_\perp$ direction. The density of $y$ is $(1-y/k)^{k-1}$, equal to one on $[0,1]$ when $k=1$. This follows by normalizing independent standard complex Gaussians. On $0\le y\le1/2$ the density is at least $1/2$ by Bernoulli's inequality.

In these variables every Hermitian quadratic has the form
$$
 g=A(\xi)+yB(\xi)+r(y)\operatorname{Re}C(\xi),\qquad
 r(y)=\sqrt{tx/p}.
$$
Here $A,B$ are real Hermitian quadratic forms in $\xi$ (a constant is allowed), and $C$ is complex linear. The even part is affine in $y$ by expansion. We have $r\le1$ since $t(1-ut)$ increases on $[0,1]$, and $r\ge1/\sqrt2$ on $[0,1/2]$. Put $M=\mathbb E_\xi(|A|+|B|+|C|)$. As $\mathbb E y=k/(k+1)$, we have $\|g\|_1\le M$.

Here are useful norm comparisons, all under the indicated probability laws.

* On the complex unit sphere, a Hermitian quadratic $F$ satisfies $\|F\|_2\le4\|F\|_1$. For a standard complex Gaussian input, diagonalize the matrix of the form. The resulting random variable is a sum of independent unit-mean exponentials times the real eigenvalues. Write $t_j$ for their power sums (of the eigenvalues). Its second moment is $t_1^2+t_2$ and fourth moment is $t_1^4+6t_1^2t_2+8t_1t_3+3t_2^2+6t_4\le 16(t_1^2+t_2)^2$ by $|t_3|\le t_2^{3/2}, t_4\le t_2^2$ and $2|t_1|\sqrt{t_2}\le t_1^2+t_2$. These moment formulas follow by expanding $\prod_\ell(1-\lambda_\ell z)^{-1}$ at zero. Removing the independent radial factor can only reduce the fourth-to-squared-second moment ratio. Interpolation gives the claim. The same proof using the Gaussian fourth-moment ratios $3$ and $2$ gives bounds $\sqrt3$ and $\sqrt2$ for a real part and the modulus of a complex linear form.
* Under the cap law, $\|g\|_2\le32\|g\|_1$. For fixed $\xi$, $\ell(y)=A+yB$ has $\|\ell\|_2\le7\|\ell\|_1$. Indeed $\operatorname{Var}(y)\le1$ by the beta law, and for independent $y,y'$,
$$
 \mathbb E|y-y'|=\frac{2k^2}{(k+1)(2k+1)}\ge1/3.
$$
The identity follows by integrating the survival function of the minimum. Thus $|B|\le6\|\ell\|_1$, and the mean plus standard deviation gives the claim. Applying first the sphere bound for fixed $y$ and then Minkowski's integral inequality and this scalar bound gives $\|\ell\|_2\le28\|\ell\|_1$ on the product law. For the odd part, $\mathbb E r\ge\mathbb E\sqrt{t}=2k/(2k+1)\ge2/3$ and $\|r\|_2\le1$, giving an $L^2/L^1$ ratio at most $3\sqrt3/2$. Both parts have $L^1$ norm at most $\|g\|_1$ by the involution $\xi\mapsto-\xi$. This proves the stated bound.

## 4. Separated centers

Let $a=\sqrt s$. If $2p>1+a$, the intersection is empty. Otherwise $P_i+P_j$ has nonzero eigenvalues $1+a,1-a$. On the intersection its quadratic form is at least $2p$. Consequently
$$
 \Pr(C_j\mid C_i)
 \le \frac{1+a}{2a}
       \left(1-\frac{p(1-a)}{u(1+a)}\right)^k.                       \tag{3}
$$
Indeed in the simplex of squared Haar coordinates the event for the sum cuts off a simplex at the top vertex. Its edge fractions are $(1+a-2p)/(2a)$ toward the second vertex and $(1+a-2p)/(1+a)$ toward every remaining vertex. Multiply them and divide by $u^k$. The same formula covers $d=2$.

Assume $L\ge 2^{18}$. For $a\le1/2$ a nonempty intersection requires $p/u\le3$, hence $k\ge 2^{18}/3$. By $p/u\ge1$ the bound in (3) is at most $(2a/(1+a))^{k-1}$. Thus
$$
 32(2a/(1+a))^{(k-1)/2}\le a^2 .
$$
Indeed the ratio to $a^2$ increases up to $1/2$ by logarithmic differentiation, and already $32(2/3)^{16}<1/4$. For $a\ge1/2$ and $L\delta\ge48$, (3) is at most $(3/2)\exp(-L\delta/4)$, since $(1-a)/(1+a)=\delta/(1+a)^2$. Then $32\sqrt{3/2}\exp(-6)<1/4\le s$. In either case Cauchy–Schwarz and §3 now give (2).

## 5. Nearly coincident centers

Suppose $L\ge2^{18}$ and $0<L\delta\le48$. In particular $s\ge 9/10$. Write $\xi=e^{i\phi}\xi^{(0)}$ with the first coordinate of $\xi^{(0)}$ real nonnegative and $\phi$ uniform independent. Ignore its null exceptional set. Restrict to
$$
 |\xi_1|\ge1/(8\sqrt k),\qquad |\phi-\pi|\le\pi/3,\qquad
 0\le y\le h=\min(1/2,\sqrt{L\delta}/12).
$$
This region is outside $C_j$ up to null sets. Indeed
$$
 x-|\langle e_j,z\rangle|^2
 =\delta(x-ut|\xi_1|^2)-2\sqrt{s\delta xut}\operatorname{Re}\xi_1
 \ge\frac{\sqrt{s\delta p u/2}}{8\sqrt k}
 >\frac{u}{k}\,\frac{\sqrt{L\delta}}{12}\ge x-p .
$$

We give lower bounds for the absolute mass retained on this region. First, the integral of $|a_0+b_0\cos\theta+c_0\sin\theta|$ on $[-\pi/3,\pi/3]$ with measure $d\theta/(2\pi)$ is at least $(|a_0|+\sqrt{b_0^2+c_0^2})/56$. Indeed if that integral is $J$, testing the signed polynomial against the function equal to $+1$ on the middle half and $-1$ on the rest bounds $|b_0|\le 2\pi J/(2-\sqrt3)<24J$ for $J>0$. Testing against the sign of sine gives $|c_0|\le2\pi J<7J$. The constant test gives $|a_0|\le 3J+3\sqrt3 |b_0|/(2\pi)\le 24J$. Zero integral forces the zero polynomial.

For the radial part,
$$
 \int_0^h |A+yB|\,dy\ \ge\ \frac{h^2}{6}(|A|+|B|).
$$
In fact this integral $I$ is at least $h^2|B|/4$ by centering a possible zero at the midpoint, and $h|A|\le I+h^2|B|/2\le3I$. Also $\int_0^h r(y)\,dy\ge h/\sqrt2$. Applying the arc bound at each $y$ and then the radial bounds, with the density lower bound, retains at least $h^2(|A|+|B|+|C|)/672$ for each allowed phase orbit.

Finally, the omitted orbits have probability at most $1/64$ since $|\xi_1|^2$ has beta law $(1,k-1)$ for $k>1$ and is one for $k=1$. The sphere estimates and Cauchy–Schwarz show that at least half the $L^1$ mass of each coefficient remains. Their absolute values do not change along the phase orbit. Thus
$$
 \mathbb E_{C_i}\big[|g|{\bf1}_{C_j^c}\big]\ge h^2 M/1344
 \ge\frac{L\delta}{192\cdot1344}M \ge \delta\,\|g\|_1.
$$
Here $192\cdot1344=258048<2^{18}$. This is precisely (2). Importantly, the estimate is quadratic in the shell width even for a test vanishing at the cap boundary.

For $d=2$ and $p\ge10752/10753$, nonempty intersection requires $a\ge 2p-1$, so $s\ge 9/10$ and $L\delta\le 4p^2\le4$. Now $|\xi_1|=1$ and the same region argument works with $h=\min(1/2,\sqrt{L\delta}/2)$. We keep every phase orbit, so the lower bound is $h^2 M/672\ge L\delta M/(16\cdot672)$. This suffices since $16\cdot672=10752$.

## 6. Where the sufficient test breaks

In a qubit trine the three ideal effects have weights $2/3$ and pairwise squared overlaps $1/4$. Take $g=1$ and $p=51/100$. At $p=1/2$ the two Bloch hemispheres have axes separated by $2\pi/3$ and intersection mass $1/6$ by uniform longitude around the normal to their axes. Increasing $p$ removes only $1/100$ of the mass of each cap. Hence the intersection mass is at least $1/6-2/100>(1/4)(49/100)$. This contradicts (2) in that regime. It says nothing against compatibility there. To settle the remaining range one needs a different allocation or a comparison using several outcomes together.

## 7. All qubits by keeping the initial energy

The pair test fails for some qubit parameters. We now give a different proof which covers the entire qubit range. It adapts the Gaussian construction of [Zhang and Chen, Eqs. (4)–(10)](https://arxiv.org/abs/2612.03902). The new ingredient here is a cut on the fraction of the squared norm coming from the initial **one-dimensional** component. Neither the hidden length nor the update count needs to appear in the common parent.

Let $d=2$, and use $\pi_i=a_i/2$ and $Q_i=I-P_i$ in the notation of §2. Both $P_i$ and $Q_i$ have rank one, with $\sum\pi_iQ_i=I/2$. Let $\gamma$ be the standard circular complex Gaussian of covariance $I$ in two dimensions. Fix $h>0$. Perform the following construction for the requested frame.

1. Choose $i$ with law $\pi$. Start at $Z_0$ distributed as $\gamma$ conditioned on $\|Q_iZ_0\|^2<h$. Write $X=\|P_iZ_0\|^2$, $Y=\|Q_i Z_0\|^2$. Thus $X$ is unit exponential, independent of the truncated unit exponential $Y$.
2. Independently choose $N$ with probability $(1-e^{-h})e^{-nh}$ at $n=0,1,\ldots$. Perform $N$ independent random updates. Each draws $j$ from $\pi$ and a fair sign, then replaces $z$ by
$$
                  z\ \pm i_{\rm im}\sqrt h\, Q_jz/\|Q_jz\|,
$$
where $i_{\rm im}=\sqrt{-1}$. Denote the endpoint by $Z$. A zero denominator can be assigned any unit direction in that line with a fair sign. It occurs with probability zero.
3. Report the original label $i$ only on the event
$$
                    X/(X+hN)>2p-1.                                 \tag{4}
$$
Otherwise report loss. In particular we keep the original label and allow updates along other lines.

**Common output law.** For each fixed $j$ the update of a fresh Gaussian has the law conditioned on $\|Q_jz\|^2\ge h$. It increases this coordinate energy by $h$, rotates its uniform phase by an angle depending only on its radius and the sign, and leaves the independent complementary coordinate unchanged. This uses memorylessness of the exponential distribution. If $K$ denotes the mixed update kernel and $\nu$ the initial mixture, then $\gamma=(1-e^{-h})\nu+e^{-h}\gamma K$. Iteration has residual mass $e^{-h(n+1)}$ after the first $n+1$ terms. Thus the unconditional law of $Z$, before the reporting decision, is precisely $\gamma$.

For fixed $h$ each reported joint submeasure of $Z$ is dominated by $\gamma$. Its Radon–Nikodym derivative is a response to the parent $zz^*\,d\gamma(z)$. Integrating out radius and global phase with weight $\|z\|^2$ converts these to responses to the same $2P_z\,d\mu(z)$ as in §2. In particular the measurement need not know the frame before sampling. The resulting live effect is $\mathbb E[ZZ^*{\bf1}_{\{\text{label }i\}}]$.

**Retained moment.** Condition on the initial label, $X,Y,N$. Initial phases give $XP_i+YQ_i$ in expectation. Each subsequent fair sign cancels the mixed terms, and the update adds $hQ_j$ to the conditional second moment since $Q_j$ has rank one. Averaging over $j$ adds $hI/2$. Put $B_h=hN$ and $\tau=2p-1$. The $i$th effect therefore equals
$$
 \pi_i\mathbb E\left[{\bf1}_{\{X/(X+B_h)>\tau\}}
             (XP_i+YQ_i+B_h I/2)\right].                            \tag{5}
$$
Take $B$ unit exponential independent of $X$ and realize $B_h=h\lfloor B/h\rfloor$. Since $0\le Y<h$, the limit of (5) follows by dominated convergence, with a null threshold boundary. Write $S=X+B$ and $R=X/S$. Their joint density is $s e^{-s}$ for $s>0,0<r<1$, giving uniform $R$, independent of $S$ with mean 2. On $R>\tau$ the mean of $R$ is $p$. The limiting effect is exactly
$$
            2\pi_i(1-\tau)\big(pP_i+(1-p)I/2\big)
              =2(1-p)D_p(a_i P_i).
$$
The attainable tuples of a fixed parent with a fixed finite number of labels form a compact set by the same weak-star argument as in §2, now imposing the sum-one constraint. Hence the limiting effects, including the loss effect, are attainable. This proves (1) for **every qubit POVM**. The proof does not require a bound on its number of outcomes.

For $d>2$ the complement of one input ray is no longer a line. A single increment along its normalized projection then adds a direction-dependent projector instead of $Q_j$, and the complementary energy is not unit exponential. Thus (5) cannot simply be asserted in those dimensions.

## 8. Block extension, still with the same parent

In every $d$ the conclusion also holds for all POVMs that are block diagonal for some orthogonal decomposition into blocks of dimension at most two. The decomposition may change with the measurement. It suffices to refine the labels by blocks and by rank one. Randomization and postprocessing of these POVMs are allowed as well.

Here is a support-function argument avoiding a parameterized selection of responses. At a Haar vector $z$, write $T=\|\Pi z\|^2$ for its squared projection on a block of dimension $b=1$ or $2$. There is at most one block with $T\ge p$ up to null sets. Use just this block, or loss if there is none. A full two-dimensional block was already treated in §7. For a proper block, condition on $T=t>p$ and on the normalized in-block ray $v$. Averaging over the remaining direction and relative phase gives conditional mean projector
$$
                  t P_v + (1-t)(I-\Pi)/(d-b).
$$
At each $t$ apply the block result at visibility $p/t$ to that block's complete refined POVM. For a line this just assigns the weights of its scalar POVM. For a label $a_i P_i$ the conditional mass and in-block moment of the response under uniform $v$ are
$$
 a_i(1-p/t)^{b-1},\qquad
 a_i(1-p/t)^{b-1}\left((p/t)P_i+(1-p/t)\Pi/b\right).
$$
These coincide with the corresponding moments of the weight $a_i{\bf1}_{|\langle e_i,z\rangle|^2\ge p}$ conditional on $t$. Thus the conditional full projector moments also agree.

For any Hermitian tests on all labels, subtract the loss test so it is zero. The conditional expectation of the pointwise maximum dominates the sum of the tested conditional moments just derived, since some admissible block responses realize them at each $t$. This inequality has measurable sides and requires no simultaneous choice of those responses. Integrating and using disjointness of the eligible blocks gives the support inequality for all desired cap moments from §2 at once. Compactness and separation give common-parent simulation. In particular this extension does not put the decomposition into the parent.

The unresolved region for general measurements has $3\le d\le262144$ and $(d-1)p/(1-p)<262144$. The pair condition is sufficient only. Its failure alone is not an obstruction to a common parent.
