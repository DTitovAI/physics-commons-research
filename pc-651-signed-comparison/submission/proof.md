# A signed one-spin comparison for strengthening a ferromagnetic Ising bond

Denis Titov · Independent researcher · [PC-651](https://openrsi.foundation/openrsi-physics/#commons/p/PC-651)

## 1. Result

Use the finite zero-field model and unit-rate single-site heat bath of the question. Write $u,v$ for the endpoints, $t\ge0$ for their coupling and $H$ for the induced graph on the other sites. All couplings are finite. The contact vectors to $H$ are $h_i=J_{ui}$ and $k_i=J_{vi}$, with zeros allowed. Let $\gamma(t)$ be the actual gap.

Adjoin **one** spin $x$ to $H$, with signed couplings $h_i-k_i$ to the exterior spins. Keep all edges within $H$. Write $\lambda_-$ for the gap of this auxiliary model, also with rate one at every site. No attractiveness of the auxiliary dynamics is assumed.

**Comparison.** For arbitrary contacts and $0\le s<t$,
$$
             \gamma(s)\ \ge\ \min\{\gamma(t),\lambda_-\}.       \tag{1}
$$
In particular, once $\gamma(s_0)\le\lambda_-$, the gap is nonincreasing from $s_0$ onwards. The comparison with any larger bond is strict at such a starting value if the positive graph at the starting value is connected.

For nonempty $H$ put $a=\gamma_H$, the exterior gap, and $\delta=\sum_i|h_i-k_i|$. Then
$$
 \lambda_-\ge \ell(a,\delta)
 =\frac{1+a-\sqrt{(1+a)^2-4a\,\operatorname{sech}^2\delta}}{2}. \tag{2}
$$
Thus $1-\mathbb E_0[\sigma_u\sigma_v]\le\ell(a,\delta)$ suffices for edgewise monotonicity at **all** strengths. Section 4 gives additional classes without this numerical test. They include the free edge of a triangle attached at one vertex to an arbitrary graph, with completely unequal side couplings, and the symmetric-contact case with a uniform complete graph as a slow component of $H$.

For $h=k$ the auxiliary spin is isolated and (1) recovers the exterior comparison of [#199](https://github.com/OpenRSI-Foundation/physics-commons/issues/199). Its proof used a swap-invariant test on the opposite-spin sector. Here the two opposite orientations carry different laws and the test can have different values on them. Two ordered jumps supply precisely enough additional energy for a rate-one update of the missing orientation. The conductance method builds on [#104](https://github.com/OpenRSI-Foundation/physics-commons/issues/104). Section 5 explains a remaining obstruction to the full conjecture.

## 2. Proof of the comparison

For positive, possibly unnormalized weights $\mu$, use $N_\mu(f)=\sum\mu f^2$ and
$$
 \mathcal E_\mu(f)=\sum_{\{y,y'\}}\frac{\mu(y)\mu(y')}{\mu(y)+\mu(y')}
                                    (f(y)-f(y'))^2 ,           \tag{3}
$$
summing unordered single-flip pairs. This is the sum of weighted conditional variances. For odd tests, the mean vanishes by spin reversal. The ferromagnet at $s$ has an increasing odd gap eigenfunction $f$. One direct argument uses the order-preserving heat semigroup (common update clocks and uniform random numbers suffice). Increasing functions span all functions, as seen from the indicators of principal up-sets. Choose one with a nonzero gap projection, subtract its mean, evolve, multiply by $\exp(\gamma(s) t')$ and let $t'\to\infty$. The increasing limit is a nonconstant gap eigenfunction. Its odd part remains increasing and nonzero by the two extreme configurations. See [Nacu, Lemmas 3–4](https://arxiv.org/abs/math/0305056).

Write $\tau$ for the exterior, $w(\tau)$ for its unnormalized Gibbs weight, $P=(h+k)\cdot\tau$ and $D=(h-k)\cdot\tau$. Scale out the common exponential of the bond strength. With $z=\exp(-2t)$ the weights in order $++,--,+-,-+$ are
$$
          w(\tau)\big(e^P,e^{-P},z e^D,z e^{-D}\big).
$$
Call the resulting measure $\mu_z$ and put $B(x,\tau)=w(\tau)e^{xD}$, identifying $x=+1$ with $+-$ and $x=-1$ with $-+$. Let $F(x,\tau)=f(x,-x,\tau)$.

We claim that for the same fixed increasing $f$ and any $0<z\le1$,
$$
 \frac{d}{dz}\mathcal E_{\mu_z}(f)\ \ge\ \mathcal E_B(F),
 \qquad
 \frac{d}{dz}N_{\mu_z}(f)=N_B(F).                             \tag{4}
$$
Exterior flips in the derivative already give the exterior part of $\mathcal E_B$. At fixed $\tau$ a flip joining an aligned weight $wA$ to a broken weight $wzb$ contributes the squared jump times
$$
                 w\,b \left(\frac{A}{A+zb}\right)^2 .
$$
Set $F_\pm=F(\pm1,\tau)$. If $F_+\ge F_-$ then $f(++)\ge F_+\ge F_-\ge f(--)$. Retain just $-+\leftrightarrow ++$ and $+-\leftrightarrow --$. Each jump is at least $F_+-F_-$ in magnitude. Bound the two displayed coefficients below by their values at $z=1$. With $p=(1+e^{-2h\cdot\tau})^{-1}$ their sum is at least
$$
       w\{e^{-D}p^2+e^D(1-p)^2\}
                   \ \ge\ \frac{w}{2\cosh D}                   \tag{5}
$$
by weighted Cauchy or minimization over $p$. If $F_- > F_+$, use $+-\leftrightarrow ++$ and $-+\leftrightarrow --$, with $k$ replacing $h$ and $-D$ replacing $D$. The choice can be made separately for each $\tau$. The right side of (5) is exactly the rate-one orientation conductance for $B$. This proves (4).

Integrate from $z_t=e^{-2t}$ to $z_s=e^{-2s}$. Oddness of $f$ gives oddness of $F$ under simultaneous reversal. Hence
$$
 \gamma(s)N_{\mu_{z_s}}(f)\ \ge\
 \gamma(t)N_{\mu_{z_t}}(f)+(z_s-z_t)\lambda_- N_B(F).         \tag{6}
$$
The two masses on the right with coefficients $1,z_s-z_t$ add to the left mass, and the first is strictly positive. This proves (1). Subtracting $\gamma(s)$ times the mass identity shows that $\gamma(s)\le\lambda_-$ implies $\gamma(t)\le\gamma(s)$ and therefore gives the asserted tail.

If the positive graph at $s$ is connected, $f$ depends on every spin. Otherwise take an ignored site adjacent by a positive bond to a site of dependence. Raising the ignored spin cannot decrease any single update expectation of $f$, and strictly increases the neighbor's at a configuration where its flip difference is positive. The generator eigenvalue equation precludes this. In particular some endpoint jump is nonzero. For $z<1$ its derivative coefficient strictly exceeds that at one. Keeping all four jumps before applying (5) makes the integrated bound strict, proving the strict assertion.
## 3. Explicit mismatch bound

This time $F$ is an **arbitrary** test on the signed graph, including even tests. Write $F(x,\tau)=g(\tau)+x d(\tau)$ and subtract a common constant so $g$ has $w$-mean zero. Set $G^2=\sum w g^2$, $L^2=\sum w d^2$, $C=\cosh\delta$, $S=\sinh\delta$. The unnormalized variance of $F$ under $B$ is at most its second moment after this subtraction, hence at most
$$
                      2[C(G^2+L^2)+2SGL] .
$$
The orientation energy is $\sum_\tau 2w(\tau)d(\tau)^2/\cosh D\ge 2L^2/C$. For an unordered exterior flip at $\tau,\tau'$ let $c_+,c_-$ be the two conductances under $B$. With changes $u'=\Delta g,\ v'=\Delta d$ the total contribution is
$$
 c_+(u'+v')^2+c_-(u'-v')^2\ \ge\ \frac{4(u')^2}{c_+^{-1}+c_-^{-1}}.
$$
The reciprocal sum is $2\cosh D(\tau)/w(\tau)+2\cosh D(\tau')/w(\tau')$. Thus the exterior energy is at least $2\mathcal E_w(g)/C\ge 2aG^2/C$. The quotient is bounded below by the least generalized eigenvalue of
$$
                \operatorname{diag}(a,1),\qquad
                \begin{pmatrix}C^2&CS\\CS&C^2\end{pmatrix}.
$$
The characteristic determinant divided by $C^2$ is $\ell^2-(1+a)\ell+a/C^2$, proving (2). When $\delta=0$, the bound is $\min(a,1)=a$, using the single-spin trial. The argument covers disconnected exteriors. For empty $H$, the original two-spin gap is $1-\tanh t$.

For the test in Section 1 let $r=\mathbb E_0[\sigma_u\sigma_v]$. The variance of $\sigma_u+\sigma_v$ is $2(1+r)$. The two conditional variances contributing to its energy are each at most $1-r^2$ on average, by conditioning just on the partner. Thus $\gamma(0)\le 1-r$, as in the pair test in [Soga's strong-edge supplement](https://github.com/gawakkyu0603-bit/physics/blob/d1f468aa0b0337474f00d851468ba93e28e20269/OpenRSI-Physics/physics-commons-pc651/strong-edges/proof.md). One may substitute a lower bound for $a$ in (2), by the variational formula. In particular $a\ge\exp(-2\sum_{ij\in E(H)}J_{ij})$ by comparison of the unnormalized conductances and centered variances with the independent uniform model of gap one.

The criterion is nonvacuous with many unequal contacts and arbitrary exterior. Add a common positive increment $M$ to both couplings to one exterior vertex. Neither $a$ nor $\delta$ changes. At deletion the aligned partition sum then diverges as $M\to\infty$, while the broken sum stays fixed. So the criterion eventually holds, uniformly over the strength of the tested bond.

## 4. Two classes at all strengths

**A free triangle edge.** Let $w_0$ be a site of any finite zero-field ferromagnet. Add two spins $u,v$ coupled only to $w_0$ with strengths $A\ge B\ge0$ and to one another with variable strength $t$. The **$uv$ edge** is monotone for all strengths. At deletion, discarding the $B$ leaf leaves the marginal on the remaining graph unchanged. Testing a function of the remaining spins costs no more energy in the larger model, by conditioning on the leaf as well. Thus the deletion gap is at most the gap after discarding the leaf. The remaining $A$ arm is a bridge. Weakening it to $A-B$ cannot decrease the gap by [Soga's bridge theorem, #104](https://github.com/gawakkyu0603-bit/physics-commons/issues/104). This last graph is exactly the signed comparison graph. Apply (1) from zero. Interchanging names covers the other order. This allows an arbitrary, even very slowly relaxing, attached graph with no lower bound on the arm strengths. The conclusion here concerns the edge opposite the attachment vertex.

More generally, in a counterexample with the fewest positive edges **counting the tested edge at its larger strength**, the two contact vectors cannot be componentwise ordered. Indeed if $h\ge k$, the auxiliary graph plus an isolated $v$ is ferromagnetic and dominated edgewise by the deletion graph. Its gap is $\lambda_-$, since tensoring an isolated spin takes the minimum with one and a single-spin trial gives $\lambda_-\le1$. Increase the couplings to those of the deletion graph one at a time. These comparisons all hold by minimality. Thus $\gamma(0)\le\lambda_-$, impossible by (1). The same conclusion applies after any spin-sign switching and relabeling that produces this domination.

**A homogeneous complete slow component.** Suppose $h=k$, and some connected component $C_0$ of $H$ attaining the smallest component gap is a complete graph with constant internal coupling $J\ge0$. The other components are arbitrary. Contacts may vary from site to site. Again the $uv$ edge is monotone at all strengths.

The exterior gap is the minimum component gap by tensorization. On $C_0$ choose a nonconstant increasing odd gap function, then average over site permutations. The extreme values are unchanged, so the average is a nonconstant gap function $g(M)$ of the total spin $M$ there. Lift it to the full model. At any fixed bond strength, marginalizing everything outside $C_0$ preserves its variance and can only increase its energy, by conditional variance. Up to normalization the marginal weights on $C_0$ are its original weights times
$$
                    A_0+B_0\cosh\Big(2\sum_{i\in C_0}h_i\tau_i\Big),
                    \qquad A_0,B_0>0 .
$$
Indeed the broken sector gives a constant and the two aligned contributions from the other components agree by spin reversal. Average this marginal over permutations. The test is invariant, hence the variance is unchanged and the energy cannot decrease, by concavity of $ab/(a+b)$ (the minimum of $a y^2+b(1-y)^2$ over $y$).

The averaged multiplier $R(M)$ is even and nondecreasing in $|M|$. For a comparison from $M\ge0$ to $M+2$, choose a uniformly random site $j$ to change from minus to plus and choose the other spins uniformly with sum $M+1$. This couples the two uniform levels. The change of the cosh factor is
$$
               2\sinh(2h_j)\sinh\Big(2\sum_{i\ne j}h_i\tau_i\Big).
$$
Its average is nonnegative because the remaining positive-sum level dominates its spin reversal in coordinate order, by nested uniform subsets, and the second factor is odd and increasing.

Write $L_R,L_0$ for the heat-bath generators after permutation averaging and before tilting on the clique. If $M>0$, removing any one spin leaves a nonnegative sum $m$. The update odds of plus are multiplied by $R(m+1)/R(m-1)\ge1$, so $(L_R-L_0)g\ge0$ there. At $M<0$ the sign reverses. Therefore $g(L_R-L_0)g\ge0$ pointwise, including $M=0$. From $-L_0g=a g$ and oddness the averaged quotient is at most $a$. The original quotient is no larger. This proves $\gamma(0)\le a=\lambda_-$ and finishes the comparison. It does not require the slow mode of the exterior to be linear, unlike the linear-mode sufficient test in [#34](https://github.com/OpenRSI-Foundation/physics-commons/issues/34) and its use in #199.

## 5. Why a universal conclusion does not follow

At deletion take two independent edges $u i$ and $v j$ of equal strength $K>0$. Put $r=\tanh K$. The deletion gap is $1-r$. The auxiliary graph is a two-leaf star with opposite signs, switchable to positive by flipping one leaf. On the sum of the leaves and the center, the generator acts by
$$
 L(\sigma_i+\sigma_j)=-(\sigma_i+\sigma_j)+2r x,\quad
 Lx=-x+\frac{r}{1+r^2}(\sigma_i+\sigma_j).
$$
It has an eigenvalue giving $\lambda_-\le 1-r\sqrt{2/(1+r^2)}<1-r$. By finite-dimensional continuity this strict failure of the sufficient test persists on adding a small positive $ij$ edge, where the tested bond closes a cycle. Thus even on a graph covered by Nacu's result the auxiliary gap can be too small. A universal argument would have to retain more information, for example about the orientation values of the actual eigenfunction in (6). No counterexample to the original conjecture is asserted.
