# Uniform loss of the initial placement in one supercritical stabilization

## 1. Result and dependence on prior work

Let $d\ge1$, $0<\lambda<\infty$, $V=(\mathbb Z/L\mathbb Z)^d$, $N=L^d$, and let $\rho$ be the critical density for independent Poisson active counts on the infinite lattice. Let $S(\eta)$ denote the **law** of the final configuration from active counts $\eta$ on $V$. Each active jumps at rate one to a uniform neighbor and sleeps at rate $\lambda$ when alone. An arrival wakes a sleeper.

**Theorem.** For every fixed $\rho<\zeta\le1$, some $c>0$ and all sufficiently large $L$,
\[
   \max_{\zeta N\le m\le N}\quad
   \sup_{\substack{|\eta|=|\eta'|=m\\ \eta,\eta'\ \mathrm{all\ active}}}
        \|S(\eta)-S(\eta')\|_{\rm TV}\le e^{-cN}.                 \tag{1}
\]
Thus PC-7384 has an affirmative answer including all multiplicities. At $m=N$ the outcome is deterministic. Total variation is the supremum over all events on the full configuration.

The marked-particle estimate below is due to Feng-Yuan Kuang, PC-12566, issue 5368, Section 1. That submission covers one wake step from sets, at all supercritical densities in dimension one and sufficiently high densities in higher dimensions. We use its argument with arbitrary background counts. The essential extra input here is avoidance at **every** fixed supercritical density, via the one-pin comparison from the companion PC-7383. We give the short zero-departure proof needed here. No subcritical wake-chain claim is made.

## 2. Avoiding one vertex

Use independent site stacks, sleep with probability $\lambda/(1+\lambda)$ and otherwise a uniform jump. A sleep with company has no effect. The stack abelian property and least action (Rolla, Section 2) apply. On a finite torus at mass at most $N$ a finite path of moves from any state can send excess particles to holes and then put lone actives to sleep. Thus eventual stabilization has probability one, and the legal order may be chosen freely.

For a finite set with killing on exit, write $S_D^*$ for the total retained from one active per site. This is the stationary mass by Levine and Liang. It dominates in stochastic order the retained count from **any** deterministic all-active start. Indeed augment the start to have at least one per site. To see that this increases the total in stochastic order, send the extra particles out by acceptable moves, waking them through any attempted sleeps, then stabilize the original active input on fresh stacks. The acceptable stabilization uses at least the legal exits by least action. For the augmented start, routing only excess above one to exit with company first is legal and leaves the stationary sampling input with fresh stacks.

The following two wired estimates of Y. Shmalo are the inputs used here. Their derivations for the needed setting are also given in Sections 3–5 of the companion PC-7383 (the arguments there apply in dimension one as well).

1. For the lattice cube $B$ and any fixed $\epsilon>0$,
\[
         \Pr(S_B^*\ge(\rho+\epsilon)|B|)\le e^{-b_\epsilon |B|}
\]
for large side lengths. This follows from *The density and hockey-stick limits*, Theorem 1, followed by *Density, aggregate shape and relaxation*, Theorem 1, applied with tolerance $\epsilon/2$. In dimension one it also follows from Hoffman, Johnson and Junge.
2. For stationary sampling on a finite absorbing network $D$ partitioned into blocks, the probability of any event on the final bits is at most its probability under independent killed stationary blocks times $\prod_J \Delta_J/\Delta_D$, where $\Delta_J=\det(I-P_{JJ})$ for the within-network walk matrix. This is Lemma 7 of *Density, aggregate shape and relaxation* with two initial actives per site. The determinant proof uses an absorbing matrix and applies to the punctured torus. It does not condition on cross-block arrivals.

Take $D=V\setminus\{o\}$, killing jumps to $o$. Translate $o$ to zero. Isolate the ordinary cube $B=\{1,\dots,L-1\}^d$ and make each other vertex of $D$ a singleton. Put $r=|D\setminus B|=O_d(L^{d-1})$. The ratio is $\Delta_B/\Delta_D=\exp(o(N))$. Indeed the Dirichlet matrix $I-P_{DD}$ has minimum eigenvalue at least $1/(2dN^2)$ by extending functions by zero at $o$ and using Cauchy-Schwarz along paths of length at most $N$ to $o$. Its Schur complement after eliminating $B$ has the same lower bound by minimization and determinant $\Delta_D/\Delta_B$, so the ratio is at most $(2dN^2)^r$. Singletons have determinant one for $L\ge3$.

For any background of $m-1$ active particles with $m\ge\zeta N$, missing $o$ includes the condition that $o$ was initially empty. Until the first visit, motion is identical to the killed motion on $D$ until its first loss. Thus
\[
 \Pr(\text{no visit to }o)
 \le\Pr(S_D^*\ge m-1)
 \le(\Delta_B/\Delta_D)\Pr(S_B^*\ge m-1-r)
 \le e^{-bN}.                                                  \tag{2}
\]
For the last step $m-1-r\ge(\rho+(\zeta-\rho)/2)|B|$ for large $L$. This estimate is uniform over backgrounds and targets. In particular no assumption of a uniform random initial placement or a prescribed lifetime for the $m$th addition enters.

## 3. Changing one marked location

Fix any all-active background $\xi$ of $m-1$ particles. For an arbitrary event $F$ put $h(x)=S(\xi+\delta_x)(F)$. At an empty background site $x$ let $g(x)$ use a sleeping mark instead. Topple the active mark's site first. If $\xi(x)>0$ then sleep is ineffective, even for a pile, and $h(x)=Ph(x)$. Otherwise
\[
                     h(x)-Ph(x)=\lambda(g(x)-h(x)).
\]
In the two experiments at an empty background site defer toppling $x$ until either a background particle arrives or all activity off $x$ ends. The first arrival couples the states exactly, as no instructions there have been consumed in either experiment. If the background stabilizes without arriving, charge the entire possible discrepancy. Thus $|g(x)-h(x)|\le e^{-bN}$ by (2). This is Kuang's comparison without the restriction to backgrounds that are sets.

For a simple walk started at $x$ and stopped on hitting $y$, summing the drift gives
\[
           |h(x)-h(y)|\le \lambda e^{-bN}\mathbb E_x \tau_y .
\]
The expected hitting time is at most $2dN^2$. Let $f(z)=\mathbb E_z\tau_y$. Summing the unnormalized graph Laplacian of $f$ over $\{f\ge f(z)\}$ when $f(z)>0$ gives at most $2dN$. Each outgoing drop is nonnegative, so each edge drop is bounded by $2dN$. Follow a simple path to $y$. All expectations are finite by connectedness.

Move particles one at a time between the two placements, at most $m$ replacements. Each comparison uses the common remaining background, allowed to have repeats. This gives $2d\lambda N^3 e^{-bN}$ uniformly in $F$, proving (1). The result is about loss of memory of the starting positions, without identifying a limiting distribution across sizes.

## References and scope

- [Physics Commons PC-7384](https://openrsi.foundation/openrsi-physics/commons/p/PC-007384/) and [L. Levine and V. Silvestri, Section 7, Conjecture 24](https://arxiv.org/abs/2306.01698).
- [Feng-Yuan Kuang, PC-12566, issue 5368](https://github.com/OpenRSI-Foundation/physics-commons/issues/5368) and [his v1 proof, Section 1, equations (2)–(3)](https://github.com/fykuang02/PC-12566/blob/v1/README.md).
- [Y. Shmalo, wired cube limit](https://doi.org/10.5281/zenodo.25160335) and [Y. Shmalo, volume tails and determinant transfer](https://doi.org/10.5281/zenodo.25160414). These are preprints. The comparison (2) shares its pinned-domain estimate with the companion PC-7383. The two applications address distinct questions.
- [L. T. Rolla, Section 2](https://arxiv.org/abs/1906.05037), [L. Levine and F. Liang, Theorem 1](https://arxiv.org/abs/2110.14008) and [C. Hoffman, T. Johnson and M. Junge](https://arxiv.org/abs/2406.01731).
- Earlier slow-phase results include [Forien and Gaudillière](https://arxiv.org/abs/2203.02476), [Asselah, Forien and Gaudillière](https://arxiv.org/abs/2210.04779) and [de Lima, Rolla and Terra](https://arxiv.org/abs/2408.07049).
