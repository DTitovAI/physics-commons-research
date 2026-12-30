# An explicit single-well family beyond the old tail conditions

This supplement to [the planar result](proof.md) uses its finite-scale inequality (5) with the constants from [the estimates](estimates.md). It makes membership quantitative for a particular family near the usual 12–6 interaction. The amplitude below is a very conservative sufficient bound. It is not an estimate of the largest perturbation, a proposed experimental parameter or a claim of priority for the pure 12–6 case.

Section 5 also proves the result for a weighted open ball of perturbed profiles around the modulated tail with **no pressure tuning**. The spacing in that version is selected by the potential itself.

## 1. The family

Use the triangular lattice, normalization and linear pressure $p$ of the main text. Put $Z_j=\sum'_{z\in\Lambda}|z|^{-j}$ and $B=2Z_{12}/Z_6$. The scaled Lennard–Jones reference $V(r)=r^{-12}-B r^{-6}$ has $p(V)=0$. For $5/4\le a\le3/2$ define
$$
 f(r)=(1+r^2)^{-3},\qquad
 h_a(r)=-(1+r^2)^{-a}\big[2+\sin(2\log(1+r^2))\big],\qquad
 C_a=-p(h_a)/p(f).
$$
**Claim.** For every $0<c\le10^{-120}$ the single-well potential
$$
 U(r)=V(r)+c(h_a(r)+C_a f(r))
$$
is stable, has finite free minimizers at every size and has the particle-centered local crystallization conclusion of PC-6135 with limiting lattice a rotation of $\Lambda$. The pressure correction fixes the comparison scale. The configurations have free boundary and no prescribed density. The long tail has an attractive force, with power from $5/2$ through $3$ for the potential. There is no global periodicity assumption on the minimizers.

Write $y=r^2$, $u=1+y$, $\theta=2\log u$. In this variable the first and second derivatives of $h_a$ are $u^{-a-1}F$ and $u^{-a-2}G$, where
$$
 F=2a+a\sin\theta-2\cos\theta,\qquad
 G=-2a(a+1)+(4-a(a+1))\sin\theta+(4a+2)\cos\theta.
$$
Thus $0<2a-\sqrt{a^2+4}\le F\le11/2$, $|G|<17$, and $G(0)=2+2a-2a^2\ge1/2$ as a function of phase. In particular $0<C_a<500$. Indeed $-p(f)\ge36/16$, $p(h_a)\le11\sum'|z|^{-2a}$ and annuli $R\le |z|<2R$, $R=1,2,4,\ldots$, contain at most $25R^2$ points. Also $1<B<2$ since $Z_{12}>6$ and $Z_6\le6+9\sum_{n\ge3}n^{-2}<12$ by disk counting at integer squared distances, with squared distance two absent.

There is exactly one well. For $y\le Y=(5/(2B))^{1/3}$ the reference second derivative is at least $12y^{-8}$, dominating the possible loss $17c$, and $f$ has positive second derivative. For $y\ge Y$ the first derivative of $V$ is at least $(3B/5)y^{-4}$, larger than the possible negative correction $3c C_a y^{-4}$. The derivative starts negative at the core and changes sign once. The potential is eventually negative and tends to zero. The binding proof of §6 of the main text gives finite minimizers.

All such minimizers have separation $d>1/2$. Otherwise the closest pair contributes at least $d^{-12}-2d^{-6}-3c$. Negative interactions are possible only for $r>3/4$. Per particle their total absolute value is below $200d^{-2}$ by summing $25(R/d)^2(2R^{-6}+3cR^{-2a})$ over $R=(3/4)2^j$, $j\ge0$. This contradicts moving one endpoint of the closest pair to infinity. The same counts with separation $1/2$ bound the negative sum uniformly, proving stability via the minima.

## 2. Why this example distinguishes the claims

For $y_k=\exp(\pi k)-1$, the second derivative of $U(\sqrt y)$ at $y_k$ equals $c G(0)(1+y_k)^{-a-2}+O(y_k^{-5})$. The positive term eventually dominates even for tiny $c$. A smooth correction with the weighted derivative bounds of [#12174, (2)](https://github.com/DTitovAI/physics-commons-research/blob/0a1ad404c16f77faa5c1e1d8cf71deed0289f7a4/pc-6135-endpoint/proof.md) for $\nu>4$ contributes $O(y^{-2-\nu/2})$ to this derivative by the chain rule. Subtracting any such correction still leaves a negative tail with positive curvature along that sequence.

By contrast, an eventually negative, algebraically decaying Gaussian mixture $\int e^{-ty}\,d\mu(t)$ with a single cut, negative measure below the cut and positive above, has eventually negative second derivative. There must be some negative mass in a compact interval strictly between zero and the cut. Indeed an atom at zero is excluded by decay, and mass confined to the cut on the negative side would give at most exponential negative decay, incompatible here with the algebraic tail. The negative contribution of this interval after multiplying by $t^2$ dominates the positive side exponentially. Absolute Laplace convergence at any fixed positive argument justifies differentiation and bounds the latter tail. Fixed changes of length or energy units preserve the distinction. This excludes the single-cut input of [#12139, (1)](https://github.com/DTitovAI/physics-commons-research/blob/9a2e46f41a9481d1f8f8376e7424acf1e149ef06/pc-6135-morse/proof.md), including the Mie and ordered exponential reference laws of #12174, even with the fast correction. We use the algebraic tail to exclude the exceptional case with negative mass only at the cut.

The decay also fails the strict exponent above three in [#6981, condition C1](https://github.com/OpenRSI-Foundation/physics-commons/issues/6981). The steep Morse core and single added power of [#11841](https://github.com/OpenRSI-Foundation/physics-commons/issues/11841) differ from this core and modulated tail. These are comparisons of stated sufficient classes. They make no assertion about every method in the literature.

**Why a second frequency was tested.** With frequency one in place of two, the attractive profile alone has a strictly negative Laplace density
$$
 -e^{-t}t^{a-1}\left[2/\Gamma(a)+\Im(t^{-i}/\Gamma(a-i))\right].
$$
Indeed by the gamma product,
$$
 \Gamma(a)^2/|\Gamma(a-i)|^2
 =\prod_{j=0}^\infty(1+(a+j)^{-2})
 \le (1+a^{-2})e^{1/a}<4 .
$$
For the inequality compare the terms starting at $j=1$ with the integral of $(a+x)^{-2}$. For the identity one can also iterate $\Gamma(z+1)=z\Gamma(z)$ and use the gamma ratio asymptotic at large positive real part. The density follows directly by Laplace integration. In particular, adding this attraction alone with a sufficiently small coefficient to the 12–6 reference still has one cut. Below its original cut the reference density is negative. The zero is simple, and on a neighborhood of the zero the derivative remains positive for small perturbations. Beyond that neighborhood the reference density is positive and growing while the added density is bounded. The mixture is absolutely integrable against the pressure and lattice sums because $a>1$. That example by itself would not show a new class.

## 3. An effective local defect bound for the reference

Here we use the previously certified pressure inequality. Precise dependencies are [Part I, (2)–(5)](https://github.com/DTitovAI/physics-commons-research/blob/9a2e46f41a9481d1f8f8376e7424acf1e149ef06/pc-6135-morse/proof.md), [Part II, §§1–5](https://github.com/DTitovAI/physics-commons-research/blob/9a2e46f41a9481d1f8f8376e7424acf1e149ef06/pc-6135-morse/certificate.md) and [verify.py, audit grid](https://github.com/DTitovAI/physics-commons-research/blob/9a2e46f41a9481d1f8f8376e7424acf1e149ef06/pc-6135-morse/verify.py). The following argument uses that input on separated configurations and avoids an unspecified constant in the compactness step of #12174.

Fix a configuration separated by $1/2$ and write $\Delta=E_V-Ne_V(1)$. Let $n=|z|^2$ for reference vectors, $P(t)=t\sum' n e^{-tn}$, $m(t)=\sum'n^2 e^{-tn}/\sum'n e^{-tn}$. For $11\le t\le12$ put
$$
 d_t=1+1/t-m(t),\qquad W_t(s)=-[1+(s-1)/d_t]e^{-t(s-1)}.
$$
Use the type A minorant $\Phi_t$ from Part II, slack $R_t=W_t-\Phi_t$, and matrix $P_X=(\Phi_t(|x_i-x_j|^2))_{ij}$. It is positive semidefinite by the nonnegative Fourier transform using the fixed spatial scaling of Part I. Write
$$
 S_t=\sum_{i\ne j}R_t(|x_i-x_j|^2)+\mathbf1^tP_X\mathbf1 .
$$
By the pressure derivative formula the normalized Gaussian excess has derivative $G'_X(t)=d_t e^{-t} S_t/P(t)$ on this interval, and nonnegative derivative everywhere. In fact $\Phi_t(0)=-\sum' W_t(n)$ by Poisson summation. The reference Laplace density $w(t)=t^5/120-Bt^2/2$ changes sign below 5. Its pressure is zero after integration against $P$. Hence the multiplier of $G'_X(t)$ in the formula for $2\Delta$ is bounded below on $[11,12]$ by
$$
 \int_{12}^{13}P(v)w(v)\,dv\ \ge\ 72 e^{-13}(12^5/120-169)>1/10 .
$$
Moreover $0<m(t)-1<10^{-6}$, $1/d_t<13$, $P(t)<7t e^{-t}$. For example use at most $9n$ points of squared norm $n$, starting at $n=3$ after the first shell. Thus $d_t e^{-t}/P(t)>10^{-4}$ and
$$
 \Delta\ge10^{-6}\int_{11}^{12} S_t\,dt .                                    \tag{A}
$$

**A numerical lower bound.** On $0\le s\le2$,
$$
 R_t(s)\ge 10^{-12}(s-1)^2 .                                                \tag{B}
$$
Here we use the exact interval construction of the linked Part II with its audit precision. For reproducibility, [contact.py](contact.py) imports that pinned implementation after checking its hash. It uses its basis, inverse estimates, projected Taylor coefficients, input intervals and uniform error radii. The large-parameter shortcuts and affine-jet subtraction are not used. On the rectangle $11\le t\le12$, $0\le s\le2$, the real slack is tested with the weight $\exp(0.34\pi s)$. Away from $|s-1|\le1/32$ the test lower-bounds the weighted value by a direct interval or by its midpoint Taylor expansion with interval second derivative. In the contact region the test lower-bounds its second derivative. The [output](contact.txt) gives a lower bound $10^{-10}$ in both tests, with 124 and 4 boxes covering the respective sets. Bounds include the error for the infinite tail. The value and derivative at 1 vanish exactly. Integration from 1 gives $10^{-10}(s-1)^2/2$ in the contact region. Elsewhere $|s-1|\le1$. Removing the weight costs at most $e^{2(0.34\pi)}<10$. This proves (B). The test reuses the earlier certificate and is not independent validation of that input.

**Counting missing neighbors without estimating the field at infinity.** At each site put $L_i=\sum_{j\ne i}R_t(|x_i-x_j|^2)$. Exclude sites with $L_i\ge10^{-24}$, and all sites within distance 2 of them. There are at most $81\cdot10^{24} S_t$ exclusions by packing. For a remaining center, every neighbor of squared distance at most two has squared distance within $10^{-6}$ of one by (B). Every pair among these neighbors is also separated by at least $\sqrt{1-10^{-6}}$, since each is itself outside the high-cost list. The cosine rule bounds the degree by six. At degree six the gaps differ from $\pi/3$ by less than $5\cdot10^{-4}$, as in §6 of the main proof. The six triangles have strictly empty circumdisks, since each is inside the radius $\sqrt2$ ball about the center, and no other neighbor can be in such a disk by the same angular separation argument as in §6. Thus each such site has a complete Delaunay star with the required singular values.

Let $M$ be the remaining sites of degree at most five, $g=P_X\mathbf1$. We have $6\le\Phi_t(0)<7$ and $W_t(s)\ge-1.01$. The latter follows by minimizing at $s=m(t)$, where the magnitude is $e^{-t(m-1)}/(1-t(m-1))$. For squared distances above two the absolute contribution of $W_t$ to a row is below $1/10$, since
$$
 \sum_{n\ge2}36(n+1)(1+13n)e^{-11(n-1)}<1/10 .
$$
Here $36(n+1)$ bounds the number in the squared-distance interval $[n,n+1)$ by packing. This also bounds the reference tail in the formula for $\Phi_t(0)$. For $i\in M$ it follows that $g_i\ge6-5(1.01)-1/10-L_i>1/2$. Off-diagonal entries between members of $M$ are nonpositive because their squared distances are at least $1-10^{-6}$ and $\Phi_t\le W_t$. Testing the positive matrix with the indicator of $M$ and the constant vector now gives
$$
 |M|^2/4\le(\mathbf1_M^t P_X\mathbf1)^2
 \le(\mathbf1_M^tP_X\mathbf1_M)(\mathbf1^tP_X\mathbf1)
 \le 7|M|S_t.
$$
Mark the excluded sites and $M$ bad. Every good triangle edge has squared length at most two. Each edge is counted at most twice, so the sum of the squared length defects in (4) of the main text is bounded by $10^{12} S_t$ by (B) with ordered pairs. Thus $A_0\le10^{27}S_t$. By (A) we may choose a single $t$ and hence one triangulation and marking with
$$
 A_0\le10^{34}\Delta.                                                       \tag{C}
$$
For zero excess use the vanishing of $S_t$ almost everywhere. No choice of $t$ varies with the scale of an interaction.

## 4. Absorption and local order

The constant $10^{70}$ of the main comparison (5) remains valid at separation $1/2$. The relevant packing bounds in the estimates now use $(1+4a'R)^2<10^6R^2$ up to $a'=200$, $(1+16R)^2<10^3 R^2$ at $a'=4$, and 81 sites at radius two. The union of good triangles uses only the original near-equilateral bounds.

Set $\Psi=c(h_a+C_a f)$ and use the nonnegative dyadic partition given by $\chi(r)$ and $\chi(r/R)-\chi(2r/R)$ for $R=2,4,\ldots$. Take $\chi=1$ up to 1, zero from 2, and $1-10v^3+15v^4-6v^5$ in between with $v=r-1$. Two derivatives suffice. In the norm of (1) the bounds for $h_a$ at exponent $2a$ and $f$ at exponent six are 512 and 1000 respectively. They follow by the chain rule using $F,G$ above and $1+r\le\sqrt{2u}$. For example $|h_a''(r)|\le79 u^{-a-1}$. The scaled partition derivatives are bounded by 6 and 75. Thus $M_R\le10^{12}c R^{-5/2}$, and $M_R^+\le10^5 c R^{-6}$ because $h_a<0$. The sum on the left of (2) is below $10^{14}c$. Since $p(\Psi)=0$, (5) and (C) imply at every free minimizer
$$
 E_U-Ne_U(1)\ge\Delta-10^{70}10^{14}c\,10^{34}\Delta\ge\Delta/2 .
$$
Trial patches give $\Delta=o(N)$ and therefore $A_0=o(N)$. The local argument in §6 applies with one detail about separation. At a good center *all* points of squared distance at most two belong to the six-neighbor star. In the limiting perfect patch this excludes interstitial points even at separation $1/2$ by the covering radius $1/\sqrt3$. More explicitly, choose centers with distances from bad or strained sites tending to infinity. Compactness gives a limiting triangular star at each site, and propagation fills a rotated unit lattice. An extra limiting point within $1/\sqrt3$ of one of these sites would contradict the no-extra-neighbor test at that site. This proves the claim for every sequence, without any particle-count dependent rescaling.

## 5. A whole neighborhood without pressure tuning

In fact there is no need to choose a pressure correction in the interaction. For any $a,c$ in §1 take **any** smooth $b$ on the positive half-line such that
$$
 \max_{0\le j\le2}\sup_{r>0}(1+r)^{2a+j}|b^{(j)}(r)|<1/100.
$$
Then the potential
$$
 \widetilde U=V+cH,\qquad H=h_a+b
$$
has one well and all the crystallization properties of §1, with spacing $\ell$ in $(.99,1)$. The same exclusion from the older classes in §2 holds for the entire ball. In particular the choices at different radii need not follow a fixed finite-parameter law. Openness refers to this weighted norm on the additive profiles, with the repulsive reference fixed. This is not a claim about genericity in other topologies.

**Shape and comparison.** We have $-4(1+y)^{-a}<H(\sqrt y)<0$. For $y\ge1$, the derivative of $h_a(\sqrt y)$ is at least $.14(1+y)^{-a-1}$. Indeed $2a-\sqrt{a^2+4}$ is increasing on this interval of exponents and exceeds $.14$ at $5/4$. The possible loss from the first derivative of $b(\sqrt y)$ is at most $.005 y^{-a-1}$, hence the derivative of the sum stays positive. For $0<y\le Y<2$ the absolute second derivative of $b(\sqrt y)$ is at most $(y^{-1}+y^{-3/2})/400$. Even after adding $17$ and multiplying by $c$, this is less than $12y^{-8}$. The argument of §1 applies with the negative bound $4c$ in place of $3c$, including separation above $1/2$. The derivative of the core still dominates as $y$ tends to zero. For $y\ge1$ the same chain rule bounds the second derivative of $b(\sqrt y)$ by $.005 y^{-a-2}$. Along the sequence $y_k$ from §2 it cannot cancel the term with coefficient at least $1/2$, so the curvature test is robust.

**Finding the scale.** Use units in which the reference spacing under test is one. With $D=B(1-\ell^6)$ the rescaled potential is
$$
 \ell^{12}\widetilde U(\ell r)=V(r)+D r^{-6}+c\ell^{12}H(\ell r).
$$
Its pressure is $-6DZ_6+c\ell^{12}p(H(\ell\,\cdot))$. This is positive at $\ell=1$ and negative at $\ell=.99$. Indeed $r|H'(r)|\le 12r^{-2a}$, so the absolute pressure of the profile on this interval is at most
$$
 12(.99)^{-3}\,25\sum_{j\ge0}2^{-j/2}<1200 .
$$
The series converges uniformly, and $Z_6>6$. At a zero of the pressure we have $0<D<50c$. Fix one such $\ell$, independent of particle number. No density constraint or additional interaction has been imposed.

**The cost of changing units.** All minimizers in these units have separation above $1/2$ since $\ell<1$. In the comparison only, replace $r^{-6}$ in the additive term by $g(r)=(1-\chi(4r))r^{-6}$, using the cutoff in §4. The change is zero at all pair distances of these minimizers and on the reference lattice, including for the pressure derivative. On $r\ge 1/4$ the sum of absolute values of $g,g',g''$ is below $5\cdot10^6$, using derivative bounds 8 and 96 for the inner cutoff. The first shell of $Dg$ after multiplication by $\chi$ thus costs at most $20\cdot50c\cdot5\cdot10^6$. On each shell $R\ge2$ we just use $g=r^{-6}$ on the support. The profile $\ell^{12}H(\ell r)$ has weighted norm at most 513 at exponent $2a$, since the loss $\ell^{-2a}$ is absorbed by $\ell^{12}$. The product rule with the same partition as in §4 gives
$$
 M_R\le10^{12}c R^{-5/2},\qquad M_R^+\le10^6 c R^{-6}
$$
for every shell, the second bound since the profile is negative. For example at $R\ge2$ a sufficient coefficient in the first bound is $96(513\cdot 2^5+50\cdot49\cdot2^8)$, and for the second use $50\cdot4^6$ at $R=1$ and $50\cdot2^6$ otherwise. The weighted sum in §4 is still below $10^{14}c$. Apply (5) to this additive term at the separated minimizer. The pressure term vanishes and (C) absorbs the error as before. Trial patches use the original potential at spacing $\ell$, so the local result follows in the original units. Even if two scales satisfied the argument, the typical-center conclusion would force them equal by considering disjoint neighborhoods of the two lattices.
