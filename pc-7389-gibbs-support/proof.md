# Every joint limit after a mixed-spin quench is supported on Gibbs states

## Scope

We address [PC-7389](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7389) and the dynamical question in [Read, Section VII, discussion around (7.11)](https://arxiv.org/abs/2406.13071). Use the dynamics and initial law in the question. For nonempty finite $X\subset\mathbb Z^d$ write the log weight terms as $\beta J_X\prod_{i\in X}\sigma_i$, $0<\beta<\infty$. Require
$$
      M=\mathbb E\sum_{X\ni0}|J_X|<\infty.
$$
In particular the interaction at every site is absolutely summable almost surely. We use stationarity of the disorder and translation covariance of the well-defined dynamics started from independent fair spins. We use only the usual local forward equations of these rate-one heat baths. Neither bounded interaction order, a moment weighted by $|X|$, exponential disorder tails, nor a construction of dynamics from summability alone is assumed.

**Theorem.** For almost every disorder realization, every weak accumulation point of $\mu_t^J$ as real time tends to infinity satisfies all finite-volume Gibbs conditionals. Every subsequential weak limit of the joint laws of $(J,\mu_t^J)$ is concentrated on such pairs. This holds at every positive temperature in every dimension. The joint laws are relatively compact. If almost surely the Gibbs measure is unique, there is convergence along all times. This last conclusion also holds in dimension one if the expected absolute sum across a fixed cut is finite.

The [additional estimates](windows.md) quantify the tail of the conditional error and give uniform future bounds for finite observations. Uniqueness of the joint limit in the unrestricted problem remains open here.

## 1. Local defects and an entropy estimate

Use natural logarithms. Let $P_i$ refresh spin $i$ with its Gibbs conditional and let $\gamma_i$ be the probability it sets plus. Write $\mu_t=\mu_t^J$. With TV equal to the supremum of event discrepancies, define
$$
 b_i(t,J)=\|\mu_t-\mu_t P_i\|_{\rm TV}
    =\mu_t\left|\,\mu_t(+_i\mid\sigma_{i^c})-\gamma_i\,\right|.
$$
The equality follows by disintegration since the exterior laws are equal. This is an average over the actual exterior. Distances are measurable by taking suprema over a countable generating algebra.

In a finite cube $\Lambda$ let $\pi_\Lambda$ have free boundary, retaining exactly the interactions contained in the cube. Put
$$
 h_\Lambda(t)=|\Lambda|^{-1}\mathbb E\,{\rm Ent}(\mu_{t,\Lambda}\mid\pi_\Lambda),
 \qquad S_i(\Lambda)=\sum_{X\ni i,\ X\not\subset\Lambda}|J_X|.
$$
Here $\mu_{t,\Lambda}$ is the actual marginal of the infinite system. At fixed $J$ and time $s$ condition on $\sigma_{\Lambda\setminus i}$. Let $p$ be the current conditional probability of plus, $q$ the conditional average of $\gamma_i$ under $\mu_s$, and $r$ the free Gibbs probability given those spins. With $\ell(x)=\log(x/(1-x))$,
$$
 |\ell(q)-\ell(r)|\le2\beta S_i(\Lambda).
$$
Indeed every possible full log odds lies in that interval and the logistic map is monotone. The average lies between the same endpoint probabilities.

For each fixed cube all probabilities of spin patterns are at least $2^{-|\Lambda|} e^{-s|\Lambda|}$ from the no-update event. Thus relative entropy can be differentiated on finite time intervals. Only clocks in the cube contribute to its marginal. The $i$-contribution at fixed disorder is the average, over the other cube spins, of
$$
 (q-p)(\ell(p)-\ell(r))
 \le -4(p-q)^2+2\beta S_i(\Lambda),
$$
since $\ell'\ge4$. In fact the two configuration masses change by opposite amounts equal in magnitude to the other-spin mass times $|q-p|$, giving exactly the displayed log difference. Integrate first at fixed disorder and then take its expectation. Nonnegativity of entropy and the finite-volume bound on its initial value give, for $0\le a<T$,
$$
 4\int_a^T\frac1{|\Lambda|}\sum_{i\in\Lambda}\mathbb E\mu_s[(p-q)^2]\,ds
 \le h_\Lambda(a)+\frac{2\beta(T-a)}{|\Lambda|}
                         \sum_{i\in\Lambda}\mathbb E S_i(\Lambda).
 \tag{1}
$$
In particular $h_\Lambda(0)\le 2\beta M$ by bounding the energy and the log normalization. The boundary average tends to zero along growing cubes. At sites with a radius-$R$ box inside, use the expected interaction sum outside that box, tending to zero by dominated convergence. On the remaining sites use $M$ and their vanishing fraction. This order of limits takes volume to infinity at fixed times.

For any finite $W$ containing $i$ write
$$
 d_{i,W}(s,J)=\|(\mu_s-\mu_sP_i)_W\|_{\rm TV}.
$$
By conditional Jensen, $\mu_s[(p-q)^2]\ge d_{i,W}^2$ whenever $W\subseteq\Lambda$. Use a fixed centered box $W$ translated to each interior site. By stationarity the expected lower bound is the same at all of them. First let the large cube grow, then increase $W$ to the whole lattice and finally let $T\to\infty$. Marginal TV increases to full TV by approximation of measurable events by the cylinder algebra. Consequently along any sequence of growing cubes,
$$
 4\int_a^\infty\mathbb E b_0(s,J)^2\,ds
       \le\liminf_\Lambda h_\Lambda(a).
 \tag{2}
$$
In particular the integral from zero is at most $\beta M/2$ after dividing by four. By Tonelli and countability, for almost every fixed $J$ all sites have finite squared-error integrals.

## 2. Arbitrary times at fixed disorder

Fix such a $J$. For a cylinder event $F$, the function $g(s)=(\mu_s-\mu_sP_i)1_F$ is square integrable by (2). It is also uniformly continuous on the whole time half-line. Indeed $\mu_s f$ for a bounded local $f$ is Lipschitz with constant $2\|f\|_\infty|\mathrm{supp}\,f|$. For fixed $J$, $P_i1_F$ is uniformly approximated by local functions by dropping the interaction tail at $i$. Uniform continuity follows by taking a uniform limit. Therefore $g(s)\to0$ along all times, since otherwise disjoint intervals of fixed length would contribute a divergent integral. This argument does not require time continuity in total variation of the infinite-volume law.

Test a weak accumulation point $\Gamma$ on the countable cylinder algebra. Since $P_i1_F$ is continuous on the compact spin space, $\Gamma=\Gamma P_i$ for every site. For any finite block condition on its exterior. The resulting distribution inside is invariant under each interior refresh almost surely, by the conditional identity tested against exterior events. The finite random-scan heat bath is irreducible by strict positivity and has the conditional Gibbs distribution as its unique invariant law. Hence $\Gamma$ obeys all Dobrushin–Lanford–Ruelle equations.

## 3. Joint-law limit

The countable product space of real couplings is Polish, the disorder marginal is fixed, and the space of spin probability measures is compact metrizable in the weak topology. Thus joint laws are tight. For a cylinder event $F$ and the radius-$R$ truncated refresh $P_i^{[R]}$, the function
$$
         (J,\rho)\longmapsto|\rho(1_F-P_i^{[R]}1_F)|
$$
is bounded continuous. Replacing the truncated refresh by the full one changes this function by at most $\min(1,\beta S_i(W_R))$ where $W_R$ is the box around $i$, by the logistic derivative bound. This error vanishes in expectation uniformly over the sequence and its limit, using the fixed disorder marginal. For the full refresh the expectations vanish at large times by Section 2 and bounded convergence. Passing first with truncation and then removing it gives zero expectation for the full expression under any joint limit. Intersecting the countably many events gives Gibbs support for the random state itself, including the case where its conditional law given $J$ is nontrivial.

## 4. Uniqueness in a subcase and the remaining issue

If for almost every $J$ there is only one Gibbs state, compactness and Section 2 give convergence at fixed disorder. The joint convergence follows by bounded convergence. More generally the same proof applies to uniqueness in an exact symmetry class preserved at every time and closed for each fixed disorder, for example spin-flip symmetry if all interactions are even.

In one dimension suppose additionally $\mathbb E C_0<\infty$ where
$$
 C_k=\sum_{\min X\le k<\max X}|J_X|.
$$
By recurrence of the measure-preserving shift and its inverse on $\{C_0\le n\}$, almost surely for some integer $n$ there are arbitrarily distant cuts in both directions with $C_k\le n$. Use increasing intervals between such cuts. All interactions meeting both sides of the interval boundary have total absolute weight at most $2n$. Two exterior conditions change a log weight inside by at most $4\beta n$ and a normalized log probability by at most $8\beta n$. Thus any two Gibbs laws are mutually dominated by the same constant $e^{8\beta n}$ on all events, first in these intervals and then by the monotone class theorem.

For clarity, the Gibbs set is nonempty compact convex by Section 2 and continuity at fixed $J$. Pick an extreme point $\Gamma$ (or successively maximize a countable determining list of cylinder expectations). Tail events have $\Gamma$-probability zero or one since conditioning on a nontrivial tail event would split it into two Gibbs laws. For any other Gibbs law the density with respect to $\Gamma$ equals its conditional expectation given each interval exterior since both laws have the same interior conditional. The reverse martingale theorem makes this density tail measurable up to null sets and hence constant. This proves uniqueness under the additional cut hypothesis.

Finiteness of the integral in (2) alone does not give an integrable first power or a Cauchy property at arbitrarily separated times. In the unrestricted case the argument leaves possible slow movement between Gibbs states. It supplies neither an example of such movement nor a proof excluding it.
