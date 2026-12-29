# An obstruction to a hierarchy of centered reversing vortices

A global test for [the uniformly damped approximation](uniform.md) and, separately, the traction family of [Section 7](../proof.md). This is a partial result about a prescribed exterior velocity. It excludes a class of possible mechanisms of failure. It does not exclude a particular vortex as one member of an arbitrary mixed family of profiles.

## 1. Statement

Fix a subsequence converging on physical compact sets to a no-slip exterior flow $u$, with actual velocity limit $a$. The prescribed vector $b$ is nonzero. For (U1), consider all subsequential locally strong $L^2$ profiles at scales $s_k\to\infty$, $s_k\le R_k$. For the traction family, consider only $s_k\to\infty$, $s_k/R_k\to0$.

Call a nonconstant profile *reversing* here if its dyadic means $m_j(v)=\int\rho(z)v(2^jz)\,dz$, with the fixed radial weight of Proposition 2, have limits $d$ as $j\to-\infty$ and $c$ as $j\to+\infty$, with
$$
c\ne0,\qquad d=-\sigma c,\qquad \sigma\ge1 .
\tag{1}
$$
No universal lower bound on the excess $\sigma-1$ is needed. Continuous limits at zero and uniform limits at infinity in particular give the specified limits of means.

**Proposition.** If every nonconstant profile in the indicated collection is reversing, then $a=b$ and all the profiles are constant. In particular failure of matching for (U1) would require at least one nonconstant profile with the signed zero-level jumps of (U4) **and** outside class (1). A single vortex, any finite chain, and a possible accumulation of undetected smaller profiles must all be considered in this statement.

## 2. The two ingredients

*Small oscillations.* Use dyadic means $m_j$, fluctuations $a_j$ and the estimate on blocks from Proposition 2 of the base proof, with the adaptations in Section 5 of [the uniform construction](uniform.md) or Section 7 of the original proof. Write $B=|b|$ and let $M\ge B$ bound the speeds on the utilized scales. For each terminal anchor $p$ with $B\le |p|\le M$, if the mean at the top of a block tends to $p$ and all its fluctuations are at most $\eta$, then for large indices the total variation of the means on the block is at most $C\eta^{1/4}$ for $\eta\le\eta_0$. The constants can be chosen uniformly over this compact annulus of anchors. Indeed the reference vector in the proof is used only for the closeness check and to orient the transported rectangle. Rotation and a finite cover of the anchor annulus by the admissible terminal neighborhoods suffice. The constant in the damping force remains the prescribed $b$ since its constant part drops out on taking curl. The block estimate for (U1) needs only $2^H\le R_k$.

*Power.* For each constant vector $p$ choose a compact lift $h_p=-p$ near the solid, solenoidal and linear in $p$. Define
$$
F\cdot p=\nu\int\nabla u:\nabla h_p-\int((u\cdot\nabla)h_p)\cdot u.
$$
This is independent of the lift by the weak equation, with the sign convention of the original Section 7. If $a\ne0$, the exterior power identity used there gives $F\cdot a=\nu\int|\nabla u|^2>0$, since $u$ cannot be a nonzero constant at a no-slip wall. Also
$$
F\cdot b\ \ge\ \nu\int|\nabla u|^2+\nu\int_{\mathbb R^2}|\nabla v|^2
\tag{2}
$$
for **each** escaping profile $v$ under consideration. Indeed take the limit of (U5) or the original (11) on the right, and drop the extra nonnegative term on the left. Retain both a fixed physical core and a fixed annulus at the escaping scale. They are eventually disjoint. Weak lower semicontinuity and exhaustion give (2). This is strict over the physical energy when a nonconstant profile is present.

## 3. Extraction without assuming the number of scales

For (U1) take $H_k=\lfloor\log_2 R_k\rfloor$. Pass to a limit at $2^{H_k}$. This top profile differs from $b$ by an $L^2$ field by (U2), so its outer mean tends to $b$. It is either constant $b$ or reversing by assumption. For the traction family take $H_k=\lfloor\log_2(R_k/32)\rfloor$. Its local profile on all the needed bounded dyadic annuli below $H_k$ is $b$ by Theorem 4 of the base proof. The upper endpoint is treated as a constant marker in this case.

Take integers $l_k\to\infty$ sufficiently slowly with $H_k-l_k\to\infty$ such that on each fixed dyadic offset from $l_k$ the rescalings converge locally in $L^2$ to $a$. This is a diagonal choice by convergence on fixed physical compact regions and the limit at infinity of $u$. The lower endpoint is a constant marker. Fix $\eta>0$ so small that the block estimate applies and $C\eta^{1/4}<B/8$.

Between these two endpoints mark every index with $a_j>\eta$. There are uniformly finitely many because Poincaré and bounded overlap give $\sum_{l_k\le j\le H_k} a_j^2\le C_1 D^2$. After a subsequence the count is fixed and each gap between consecutive marks including the endpoints is bounded or tends to infinity. Merge bounded-gap groups, keeping one representative per group, preferring endpoints. A mark cannot be a bounded distance from the lower endpoint. Consecutive retained indices now differ by quantities tending to infinity.

Extract profiles at all retained indices. Interior representatives have nonconstant limits by $a_j>\eta$ and strong local convergence, and are strictly intermediate in the traction case. Their limiting means inwards and outwards exist by assumption. On any fixed profile the fluctuations tend to zero on dyadic scales tending to zero or infinity, by finite Dirichlet integral and Poincaré. Trim each diverging gap by $L_k$ indices at each end, where $L_k\to\infty$ sufficiently slowly. It can be chosen simultaneously for the finitely many gaps so each remaining gap still has length tending to infinity, all its fluctuations are $\le\eta$, and its end means converge to the corresponding one-sided limits of the two neighboring profiles. Moreover every fixed bounded offset from a trimmed end has fluctuation tending to zero. To construct this choice, first use offsets $L$ and their fixed neighborhoods, invoke convergence at each of the finitely many scales, then increase $L$ diagonally, keeping the neighborhoods of size at most $L/2$. For a constant endpoint use its constant limit.

## 4. Matching each gap exactly

Start at the outermost retained index and go inward. The anchor $p$ at the top of the first trimmed gap is either $b$ or the inward value of a reversing top profile. Thus $|p|\ge B$. Suppose inductively a gap has upper mean tending to $p$ with $|p|\ge B$. Its means all lie within $B/8+o(1)$ of $p$ by the block estimate.

In fact the maximum fluctuation on this trimmed gap tends to zero. Otherwise along a subsequence there are indices with fluctuation bounded below by some positive number. Their distances from both trimmed ends tend to infinity by the end construction. Extract a profile there. It is nonconstant, and for every fixed integer offset its dyadic mean lies in $\overline B(p,B/8)$, by local convergence and the bound throughout the gap. Its two limiting means therefore both have strictly positive projection on $p$, contradicting reversal. This excludes even extra profiles below the original marking threshold.

Apply the block estimate again, now to the vanishing maximum fluctuation. The limiting means at the ends of the gap agree **exactly**. Across the next reversing profile the inward magnitude is at least the outgoing one, so the induction continues with an anchor of magnitude at least $B$. At the end we have
$$
a=(-1)^N\left(\prod_{i=1}^N\sigma_i\right)b ,
$$
where $N$ counts the reversing retained profiles, including the top one if nonconstant. For $N=0$ this is matching. For $N>0$ the vector $a$ is nonzero. If $N$ is odd the two force pairings have opposite signs, impossible by (2). If $N$ is even then $F\cdot b\le F\cdot a$, impossible by the strict inequality in (2). Finally $a=b$ rules out all nonconstant profiles by the power argument in the original proof or Section 5 of the uniform construction.

## 5. A real Euler example and a sharp warning about the center

[Choi, Jeong and Sim, Theorems 1.1, 1.2 and 1.4 and Remark 1.5](https://arxiv.org/pdf/2406.11379) construct a symmetric touching pair with speed $W>0$. The lab velocity $U$ induced by the two opposite uniform patches has $U(0)=(U_1(0),0)$ with $U_1(0)>2W$, and tends to zero at infinity by the kernel formula. In the moving frame $v=U-We_1$ is a steady Euler velocity with $c=-We_1$ and $d=(U_1(0)-W)e_1$. Thus (1) holds with $\sigma>1$. The stream function in that frame is the lab stream minus $W x_2$. The patch description in Remark 1.5 and odd reflection give the sign property (U12) and constancy on components off the zero stream value. The curl is bounded and compactly supported, with finite enstrophy and finite velocity Dirichlet integral by the plane div-curl relation. This tests the $q=0$ profile conditions. No realization by an exterior viscous sequence is claimed.

A translation along the symmetry axis preserves the zero stream value at the origin but changes its velocity. Indeed if $\Omega$ denotes the upper patch, the same kernel gives
$$
U_1(X,0)=\frac1\pi\int_\Omega
\frac{y_2}{(X-y_1)^2+y_2^2}\,dy>0,\qquad U_2(X,0)=0 .
$$
For sufficiently large $|X|$, $0<U_1(X,0)<W$. With this point as the new origin the inner velocity of the moving-frame field is a **positive** multiple of its outer velocity, of magnitude strictly smaller. It is not reversing. All these profiles are Euler fields; translating one is not a symmetry of the viscous problem with a fixed wall. The example explains precisely why excluding the centered model, even at many scales, does not settle PC-727. A useful next test is whether a nonzero interface displaced from the solid's collapsed position can be supplied by the viscous sequence under (U1).

## 6. Quantitative test for one displaced pair

Assume now a single nonconstant scale family, specifically a translated copy of the above pair along the symmetry axis, in the strictly intermediate range. More precisely all further rescalings at ratios tending to zero or infinity relative to its scale, among the scales in Section 1, have only constant profiles. Allow a speed multiplier $m>0$, a spatial dilation, and a rigid rotation. Use the original patch coordinates with impulse one for the offset $X$. Suppose $0<U_1(X,0)<W$. Write $A=|\Omega|$, and take $D$ with $\Omega\subset B_D$ in these coordinates.

Then $b$ and $a$ must be the outer and inner vectors of the profile. To see this, use the two gaps on either side of that scale, trimming their endpoints diagonally as above. On each trimmed gap the maximum fluctuation tends to zero directly, since a positive lower bound would give a second nonconstant profile at a separated scale. At the upper end of the outer gap the reference is $b$. At the upper end of the inner gap it is the fixed nonzero inner vector. Proposition 2 allows any such nonzero anchor, even if it is smaller than $|b|$. The same reasoning works for an arbitrary nondyadic central scale by extracting its ratio to the nearest lower power of two in $[1,2]$. This proves the identification.

Consequently $|b|=mW$, $a=(1-r)b$ with $r=U_1(X,0)/W\in(0,1)$. Write $P=F\cdot b$. The physical energy is $(1-r)P$, and the Dirichlet integral of the profile is $2m^2 A$ by the div-curl relation and invariance under spatial dilation. Thus (2) requires
$$
rP\ \ge\ 2\nu m^2 A.
\tag{3}
$$
For $|X|>D$, the integral for $U_1(X,0)$ is at most $1/(\pi(|X|-D)^2)$ by unit impulse. Hence
$$
|X|\ \le\ D+\sqrt{\frac{P}{2\pi\nu m^2 A W}} .
\tag{4}
$$
This is a bound in the normalized coordinates of this particular pair. It is not a bound in unscaled physical distance. The power can also be bounded in terms of the fixed lift. The weak limit in the core gives $\nu\|\nabla u\|_2^2\le P$, whereas the defining force pairing and Hardy estimate give $P\le\nu\|\nabla u\|_2\|\nabla h_b\|_2+(\nu/2)\|\nabla u\|_2^2$. Thus $P\le4\nu\|\nabla h_b\|_2^2$.

One more check on the energy cost follows from the centered speed bound in Theorem 1.4. The kernel $y_2/|y|^2$ on the upper half-plane has superlevels of area $\pi/(4t^2)$ at $t>0$ by completing the square. Integrating $\min(A,\pi/(4t^2))$ gives $\sqrt{\pi A}$. Therefore $2W<U_1(0,0)\le\sqrt{A/\pi}$ and (3) implies $rP>8\pi\nu|b|^2$. This last threshold for the chosen model is a consistency check only. Related energy thresholds for matching are already reported in the [original comparison notes](../sources.md), and no priority is claimed for the number.

(3)–(4) exclude sufficiently large normalized offsets for a single separated pair at fixed data. They do not exclude all intermediate offsets and cannot be applied to a member of an arbitrary chain by identifying that member's two limits with $a,b$.

## 7. A test for the route from the wall to a displaced pair

This last estimate is for (U1). Suppose on a fixed open set outside a disk $B_{r_3}$ the limiting curl is positive somewhere in the sense of positive integral against a nonnegative compactly supported smooth test. Then for every $0<r_0<r_1<r_2<r_3$ there is $c>0$ such that eventually
$$
\int_{\{r_0<|z|<r_3\}}(\omega_k)_+^2\,dz\ \ge\ c\sqrt{\epsilon_k},
\qquad \epsilon_k=\nu/s_k.
\tag{5}
$$
The analogous statement holds for the negative part if negative vorticity occurs farther out. Thus a displaced pair with both signs separated from zero would need both estimates even in a gap with zero limiting curl.

Indeed weak convergence gives a point beyond $r_3$ with $\omega_k\ge d>0$ uniformly. For each fixed $k$, $\omega_k\to0$ at infinity by local elliptic estimates and square integrability. For instance translate far unit balls in (U7), apply a gradient cutoff estimate on a smaller ball and then the interior Laplace estimate in $W^{2,2}$ using the bounded drift for fixed $k$. The sup norm there tends to zero with the $L^2$ norm on the initial ball. The exterior maximum principle in (U7), including the positive reaction term, now forces $\sup_{S_r}(\omega_k)_+\ge d$ on **every** circle $r_1\le r\le r_2$.

Write $f=(\omega_k)_+$ and $E=\int_{r_0<|z|<r_3}f^2$. Testing with $f$ times a squared cutoff between the annuli gives
$$
\int_{r_1<|z|<r_2}|\nabla f|^2\le C(1+\epsilon_k^{-1})E .
$$
This uses the nonnegative reaction, integration by parts of the divergence-free drift and the uniform speed bound. Integrate the one-dimensional circle bound $\|f\|_\infty^2\le C(\|f\|_2^2+\|f\|_2\|\partial_\tau f\|_2)$ in the radius and apply Cauchy–Schwarz. It yields
$$
(r_2-r_1)d^2\le C(1+\epsilon_k^{-1/2})E ,
$$
proving (5). On a fixed annulus with zero limiting curl, weak convergence alone gives no such upper rate, and even strong convergence without a rate would not suffice. A concrete next test is whether either sign has $o(\sqrt{\epsilon_k})$ mass in squared norm on an intervening annulus when the profile has no vorticity near the collapsed wall. This would eliminate that displaced pair. It would not eliminate patches reaching the wall or general mixed profiles.
