# A single grazing collision rules out a geometric coboundary

**PC-14353. Proposed full solution.** Let $T$ be the collision map of any finite-horizon table in the question. In particular there is no trajectory with only tangential contacts. Write $m$ for the smooth collision probability. We prove that there are no real $c$ and measurable, finite $m$-a.e. $f$ with

$$
\log J^s T=c+f-f\circ T \qquad (m\text{-a.e.}). \tag{1}
$$

Consequently $P''(1)>0$, the pressure is strictly convex on $(0,t_*)$, the equilibrium measures for distinct positive parameters in this interval differ, and the measure of maximal entropy differs from $m=\mu_1$.

The key point is to test a measurable transfer on two **images** of a strip near grazing. Both images meet stable leaves in lengths of the same order as the probability of the strip. This yields tightness even for a transfer with no prescribed growth near a singular curve.

## 1. Inputs and conventions

Use arclength $r$ counterclockwise on a lifted obstacle, the normal pointing into free space, and outgoing angle $\varphi$ measured counterclockwise from that normal. Reflecting both coordinate conventions leaves the arguments unchanged. Euclidean lengths are in these coordinates. The probability $m$ has density $\cos\varphi/(2|\partial Q|)$. We work on the invariant full-measure regular set, removing singularities and all their iterates. The involution $I(r,\varphi)=(r,-\varphi)$ preserves $m$, reverses $T$ and exchanges unstable and stable directions isometrically. Write $E$ for the sine of the angle between those directions.

Here are the precise billiard inputs.

* [Baladi and Demers, Thermodynamic formalism for dispersing billiards](https://arxiv.org/abs/2009.10936), abbreviated TF, §1.1, in particular (1.5), supplies uniform hyperbolicity, the Jacobian identity and cones. Stable slopes are in $[-K,-k]$ and unstable slopes in $[k,K]$, with $k=\kappa_{\min}>0$ and $K=\kappa_{\max}+1/\tau_{\min}$. Thus $E$ is bounded away from zero. We use ergodicity of $m$ and TF Theorems 1.1 and 1.2 at and around parameter 1.
* Use genuine local stable manifolds homogeneous at every forward iterate, with the usual quadratic strip convention $q=2$. There is a disintegration $m=\int m_W\,d\eta(W)$ into probabilities with
$$
 m_W(F)\le D\frac{\operatorname{length}(W\cap F)}{|W|},
 \qquad \int |W|^{-1}\,d\eta(W)<\infty . \tag{2}
$$
See TF, proof of Lemma 4.15, and [Baladi and Demers, On the measure of maximal entropy for finite horizon Sinai billiard maps](https://arxiv.org/abs/1807.02330), proof of Lemma 4.4 around (4.7). The latter gives the normalized density bound and identifies the integral for this proper family of the smooth measure. These are properties of the smooth measure and do not use the sparse recurrence hypothesis for constructing an entropy maximizer.
* On short enough such pieces there is a uniform $D_0$ with
$$
 \left|\log J_W T^n(x)-\log J_W T^n(y)\right|\le D_0 \qquad(n\ge1). \tag{3}
$$
This follows from TF, Lemma 2.1, (2.3), by also interchanging $x,y$. Here the Jacobian is along the actual stable tangent. By uniform contraction with a fixed prefactor one may choose pieces so short that all forward lengths are within the lemma's scale. For clarity, subdividing each original leaf into a uniformly bounded number of equal pieces preserves (2). The normalized densities are uniformly log-Hölder after factoring out inverse length, so renormalization on a piece costs a bounded factor relative to its own inverse length. If a leaf is split into $j$ equal pieces, their total contribution to the inverse-length integral is multiplied by $j$. Use pieces shorter also than half the shortest boundary circumference.

## 2. Tightness on transverse strips

Suppose (1) holds. Choose a compact set of probability greater than $3/4$ on which $f$ is continuous, by Lusin's theorem. Take the full-measure set of points obeying the ergodic frequency conclusion for this compact set, with $f$ finite and (1) valid at all forward iterates. For almost every $W$ these properties hold $m_W$-almost everywhere. Any two such points $x,y$ on $W$ have arbitrarily late simultaneous visits to the compact set, by adding their two frequencies. Their distance then tends to zero, hence the difference of their $f$ values at these visits tends to zero. Subtracting the two telescoped identities (1) and using (3) gives $|f(x)-f(y)|\le D_0$.

In particular $M_W=\operatorname{ess\,sup}_{m_W}|f|<\infty$ for almost every leaf. This function of the leaf is measurable by testing conditional tail probabilities at rational thresholds. We do not bound it uniformly.

If a family $U_e$ satisfies $m(U_e)\ge a e^2$ and $\operatorname{length}(W\cap U_e)\le b e^2$ for a.e. $W$, then

$$
 \frac{m(U_e\cap\{|f|>L\})}{m(U_e)}
 \le \frac{Db}{a}\int_{\{M_W>L\}} |W|^{-1}\,d\eta(W)
 \longrightarrow 0 \quad(L\to\infty) \tag{4}
$$

uniformly in $e$, by (2). A small ambient exceptional set alone would not imply (4).

## 3. Two regular images

Choose a tangent line to one lifted scatterer that is not tangent to any other lift. There are only countably many excluded contacts since a pair of disjoint strictly convex bodies has finitely many common tangents. Each direction from this point has a first transverse hit by finite horizon. Both branches persist on a slightly larger arc than a small closed arclength interval $J$ of positive length, for angles just inside the two grazing faces. Indeed each limiting segment is clear of every intervening body and the target hit is transverse. Only finitely many lifts need be considered locally. Departure from the source stays exterior by strict convexity.

Let $A_e$ consist of $r\in J$, $e<\pi/2-\varphi<2e$. The mass is comparable to $e^2$ by the cosine density, as are the masses of $U_e^+=TA_e$ and $U_e^-=TIA_e$. The two signs can have different targets. We establish the length bound in (4) for both.

On either branch put $(R,\Phi)=T(r,\varphi)$, $u=\cos\varphi$, $v=\cos\Phi$, with flight length $\tau$ and source and target curvatures $\kappa,\kappa'$. Here $v$ has a fixed positive lower bound. Differentiating the free flight in the direction perpendicular to the ray, then using the reflection rule, gives

$$
 d\alpha=\kappa\,dr+d\varphi,\qquad
 -v\,dR=u\,dr+\tau\,d\alpha,\qquad
 d\Phi=\kappa'\,dR-d\alpha. \tag{5}
$$

In particular $R_r=-(u+\tau\kappa)/v$ is bounded away from zero. Use $(R,\varphi)$ as coordinates up to the grazing boundary. At fixed $R$ one obtains

$$
 \left.\partial_\varphi\Phi\right|_R=-\frac{u}{u+\tau\kappa}.
$$

On the reference curve $\varphi=\pm\pi/2$, varying $r$ gives $d\Phi/dR=\kappa'+v/\tau>0$. By first working on the larger arc and then reducing $J$ and $e$, the reference graph $\Phi_0(R)$ is defined throughout the required range of $R$. Integration in $\varphi$ bounds $|\Phi-\Phi_0(R)|$ by a constant times $e^2$ on the image. On a stable graph the difference from $\Phi_0$ decreases with slope at most $-k$. The arclength factor is bounded by $\sqrt{1+K^2}$. Short coordinate charts and the length cut in §1 avoid repeated windings, so every such intersection has length $O(e^2)$. This proves the two instances of (4).

## 4. Reversal forces escape

Write $B=\log(\cos\varphi\, E)$. The area identity (TF (1.5), or take the wedge product of the two unit directions in (5)) reads

$$
 \log J^sT+\log J^uT=B-B\circ T .
$$

Reversibility gives $\log J^uT(x)=-\log J^sT(ITx)=-c+f(Ix)-f(ITx)$ since $TIT=I$. Thus $f+f\circ I-B$ is invariant and finite a.e., hence constant by ergodicity.

On both source strips $J^uT$ is bounded above and away from zero by (5). Indeed all entries are bounded, and for an unstable slope $p$ the magnitude of $dR/dr$ is $(u+\tau(\kappa+p))/v$. The determinant is $u/v$ and the two sines of the angle are uniformly controlled. Consequently $\log J^sT=\log u+O(1)$ on both strips, with uniform constants. Adding (1) at $x,Ix$ now yields

$$
 f(Tx)+f(TIx)=B(x)+\mathrm{const}+2c-\log J^sT(x)-\log J^sT(Ix)
             =-\log u+O(1). \tag{6}
$$

Take $x$ with distribution $m$ conditioned on $A_e$. The right side tends uniformly to $+\infty$ off null sets as $e\downarrow0$. Each term on the left is tight by (4) and invariance under the respective bijections. Choose $L$ with each absolute tail below $1/4$ for all small $e$. With probability at least $1/2$ the sum is at most $2L$, contradicting (6). No independence is used. This rules out (1).

## 5. Both conclusions

By TF Theorem 1.2, $P$ is convex and real analytic on $(0,t_*)$, and $P''(1)=0$ would imply (1) with $f\in L^2(m)$. Thus $P''(1)>0$. There is no affine subinterval since analyticity would then force affinity throughout. A common maximizer at two positive parameters gives a supporting affine function touching at both endpoints, so convexity forces just such an interval. Its unstable integral is finite by the positive-parameter equilibrium property.

If $m$ also maximized entropy, its affine function would attain the pressure at both 0 and 1. Equivalently, take the convex combination of the entropy bound at 0 and the variational inequality at 1 for each competitor of finite exponent. Infinite exponents cannot improve positive-parameter pressure. This forces affinity on $(0,1)$, again impossible. No assertion of continuity at zero is needed. For uniqueness at zero see [Climenhaga and Day, Theorem A](https://arxiv.org/abs/2604.25881). The exclusion applies to any entropy maximizer.

The argument uses neither a choice of periodic multipliers nor the sparse recurrence inequality. It proves strict convexity without asserting pointwise strict positivity of the second derivative at every parameter.
