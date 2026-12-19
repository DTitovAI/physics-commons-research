# Exact evaluation of the integrated overlap

Use the two coupled half-trees at sharing rate $t$ in [the tree lemma](trees.md). Write $G_t(x,y)=\mathbb P(X>x,X'>y)$ and define
$$
 (K A)(x,y)=\int_0^\infty A(z-x,z-y)\,dz,\qquad
 \langle A,B\rangle=\int_{\mathbb R^2} AB.
$$
The kernel is symmetric in the pairing on nonnegative functions by reflection at each fixed $z$. The union of Poisson exclusions giving two survival events counts the shared forbidden daughters twice before correction. Hence
$$
 G_t=G_0\exp(t K G_t),\qquad G_0(x,y)=f(x)f(y),\qquad
 G_1(x,y)=f(\max(x,y)).                                      \tag{V1}
$$
The endpoint $t=1$ uses endogeny. We also have
$$
 h(t)=\langle G_t,K G_t\rangle.                              \tag{V2}
$$
Indeed, at a test edge price $z\ge0$, the overlap of the two threshold gains is the product of the lengths of the intervals $(z-X_2,X_1)$ and $(z-X'_2,X'_1)$, taking the length of a reversed interval as zero. Integrate the two membership indicators in $x,y$ and use independence of the endpoints. Integrate in $z$. All terms are nonnegative and $h(1)<\infty$ by the logistic third moment.

## Justifying the interpolation

$G_t(x,y)$ increases weakly and continuously in $t$ for each fixed $x,y$. For monotonicity, iterate the right side of (V1) from $G_0$ with logistic boundary values independent between the two copies at depth $j$. Each iterate is increasing in $t$. On either marginal tree, a value obtained from fresh iid logistic boundary conditions at depth $j$ has the conditional law of its true message given the first $j$ levels. Couple both simulations to the two actual trees with fresh boundary samples. In each marginal the expected squared difference from the true message is twice the expected conditional variance, tending to zero by measurability and the martingale convergence theorem. This argument only uses that the simulation is correct in each marginal. Thus the iterates converge to $G_t$ since the marginal laws have no atoms.

For continuity, approximate each of the two events by an event measurable on a fixed finite depth and bounded price cutoff with arbitrarily small error. This error is independent of $t$ in each marginal. Joint probabilities of the approximations are continuous. For instance keep the first tree, attach uniform marks to its daughters, copy a daughter when its mark is below $t$, and on the second tree add private daughters by complementary thinning of a separate process. Recurse on copied daughters. At fixed depth and cutoff all possible trees in this construction are contained in a finite random tree almost surely, and at any fixed $t$ no mark hits $t$ almost surely. This proves continuity by bounded convergence. Now $h$ is continuous by domination by the integrand at one.

Set
$$
 S_t=\int_{\mathbb R^2}\big[G_t\log(G_t/G_0)-G_t+G_0\big].
$$
The integrand is nonnegative and bounded by $G_1 K G_1$ by (V1). The following calculation uses no derivative of a fixed point. For $a<b$ write $\delta=G_b-G_a\ge0$. Convexity in the first argument and (V1) give
$$
 a\langle\delta,K G_a\rangle\le S_b-S_a
   \le b\langle\delta,K G_b\rangle .
$$
By symmetry $h(b)-h(a)=2\langle\delta,K G_a\rangle+\langle\delta,K\delta\rangle$. Thus the absolute error in using $a(h(b)-h(a))/2$ is at most
$$
 (b-a)(h(b)-h(a))+\langle\delta,K\delta\rangle .
$$
Sum over a partition. For the second errors the integrand in $x,y,z$ is a sum of products of nonnegative increments at $(x,y)$ and $(z-x,z-y)$. Bound it by the maximum increment at the first point times $G_1$ at the second. This tends pointwise to zero and is dominated by the integrable product from (V2) at one. The first errors vanish by bounded variation. Summation by parts gives
$$
 S_1=\tfrac12 h(1)-\tfrac12\int_0^1 h(t)\,dt .
$$

## Evaluation

Since $h(1)=\int G_1\log(G_1/G_0)$, the coefficient in the [main proof](proof.md) is
$$
 v=\int (G_1-G_0)-\tfrac12\int G_1\log(G_1/G_0).             \tag{V3}
$$
Evaluate the finite differences together, never integrating $G_0$ alone. On $x\le y$ the first integrand is $f(y)(1-f(x))$. The integral over that half-plane is
$$
 \int_\mathbb R f(y)\log(1+e^y)\,dy
 =\int_0^1\frac{-\log(1-u)}{u}\,du=\zeta(2),
$$
using $u=e^y/(1+e^y)$. The half of the second full integral in (V3) is
$$
 \int_\mathbb R\log(1+e^x)\log(1+e^{-x})\,dx
 =\int_0^1\frac{\log u\log(1-u)}{u(1-u)}\,du=2\zeta(3).
$$
For the last step use symmetry, expand $-\log(1-u)$ and use $\int_0^1 u^{j-1}(-\log u)\,du=1/j^2$. Therefore $v=2(\zeta(2)-\zeta(3))$.

## Further check by varying the shared fraction

There is a joint version. In two copies of the original problem let the second price equal the first independently with probability $p$ at each edge, and otherwise resample it independently. Then the two centred costs multiplied by $\sqrt n$ have a bivariate Gaussian limit with variances $v$ and covariance
$$
 v(p)=\frac12\int_0^p h(t)\,dt .
$$
Reveal the two prices as a pair in the same order with the sharing coin revealed at that step. The marginal differences in the main proof are unchanged. A coin giving a fresh price contributes zero conditional covariance. The equal-price case gives $p$ times (5) with conditionally independent future completions, one from each marginal, and the subtracted square replaced by the product of the two conditional second moments with the same prefactor. These independent completions evaluate the product of the two conditional functions of the test price even though actual future prices can be coupled. At time $s$ the two completions thus share prices with probability $ps$. Four completions for the second moment still have the iid per-edge partition representation of the tree lemma. Equations (6)–(8) give $(p/2)\int_0^1 h(ps)\,ds$. Apply Section 5 to each fixed linear combination, using the same third and fourth moment estimates. This includes independence at zero and equality at one.
