# How much numerical spreading removes the oscillation?

Use the notation and step data of [the proof](proof.md), in particular $s=1/3$, and change only the second flux to $b v+u$. Take $b\in[b_0,1]$ where $b_0>f'(L)$. If desired, first cut off the scalar derivative away from the data interval as in Section 6, keeping it positive and strictly below $b_0$ globally. For example use the explicit small jumps, $b_0=9/10$, and the cutoff there. The change below is then within a globally strictly hyperbolic family. The first component and shock speed are independent of $b$. This supplement describes the sensitivity to a varying flux parameter. The counterexample in the main proof has one fixed flux.

## 1. A sufficient margin

Write $\alpha=1-b$, $S_b w_j=\alpha w_j+bw_{j-1}$, and $\nabla_-w_j=w_j-w_{j-1}$. With $C=f(R)-sR=f(L)-sL$, define

$$
 z^n=v^n+u^n/(b-s),\qquad G^n=f(u^n)-s u^n-C .
$$

The exact recurrence is

$$
 z^{n+1}=S_b z^n-\nabla_-G^n/(b-s).
$$

The exponential profile bounds in Sections 2 and 3 give $\sup_n\|G^n\|_{\ell^1}<\infty$ since $G$ vanishes at the two limiting states. For $0<\alpha$ the kernel of $S_b^k$ is binomial and unimodal. Its first difference has $\ell^1$ norm twice its maximum mass, bounded by $C_1/\sqrt{1+k b\alpha}$. For a direct proof, Fourier inversion bounds any mass by the mean of
$(1-4b\alpha\sin^2(\xi/2))^{k/2}$ on $[-\pi,\pi]$, then use $\sin(|\xi|/2)\ge|\xi|/\pi$.

Iterating and commuting the difference with the convolution therefore yields

$$
 \left\|v^n-\frac{S_b^n u^0-u^n}{b-s}\right\|_{\ell^1}
 \le C_2\sqrt{n/\alpha}\qquad(n\ge1).
$$

$S_b^n u^0$ differs from the translated step at $bn$ in $\ell^1$ by at most $\delta(1+\sqrt{nb\alpha})$, by the mean absolute deviation of a binomial variable. The shock contribution has bounded row error. With $v^{(b)}$ the continuum plateau of height $\delta/(b-s)$ between $st$ and $bt$, for $t\le T$ we obtain

$$
 \|v_h(t)-v^{(b)}(t)\|_{L^1(\mathbb R)}
 \le C_T \big(h+\sqrt{h\alpha}+\sqrt{h/\alpha}\big).
$$

In particular there is convergence for fixed $b<1$ and even for $\alpha=\alpha_h\to0$ with $\alpha_h/h\to\infty$.

## 2. Sharpness and the transition law

Suppose instead $\alpha_h/h\to\lambda<\infty$. Then $b_h\to1$. On any closed rectangle strictly inside $st<x<t,\ t>0$, we have in spacetime $L^1$

$$
 v_h(t,x)=\frac{\delta}{\theta}
  +(-1)^{j-n} A(\delta)
       \exp\!\left(-2\lambda\frac{x-st}{\theta}\right)+o(1).
$$

Indeed, the summable scalar transient of Section 2 contributes $O(h)$ spatial error, uniformly because $S_b$ contracts $\ell^1$. The translating profile gives, with $d=j-n$,

$$
 \bar v_{n+d}^n=\sum_{a=0}^{n-1}
 \mathbb E K(d+\theta a+B_{n-1-a}),\qquad
 B_k\sim\operatorname{Binomial}(k,\alpha_h).
$$

In a backward step the displacement is one cell left except on a hold, which adds one to the sampled index relative to the pure shift. No independence between different summands is required.

Put $a_*=-d/\theta$. Both $a_*$ and $n-a_*$ grow uniformly on the rectangle. The tails $|a-a_*|>N$ have total size $O(e^{-cN})$, uniformly in $h$, since $K(y)\le C e^{-c'|y|}$ and $\mathbb E\exp(c'B_k)\le\exp(k\alpha_h(e^{c'}-1))$ is bounded on the time horizon. For fixed $N$ the remaining binomial laws can be replaced in total variation by a common Poisson law with mean $\mu=\lambda(x-st)/\theta$. Indeed $(n-1-a)\alpha_h\to\mu$ uniformly in these summands and $n\alpha_h^2\to0$. One can couple each Bernoulli variable to a Poisson variable of the same mean with error $O(\alpha_h^2)$ by comparing the masses at zero and one, then add the errors and couple the difference of means by an independent Poisson increment.

Extending the new sum over all integers costs the same tail estimate for a Poisson variable $B$. The result is $\mathbb E H(d+B)$. Since $H(d+B)=\delta/\theta+(-1)^{d+B}A$ on integer arguments and $\mathbb E(-1)^B=e^{-2\mu}$, the formula follows by sending $N\to\infty$. The translating-profile bound and the summable transient also give a uniform pointwise bound on the rectangle. Hence the integral of the squared error tends to the integral of $A^2\exp(-4\mu)$, even though the oscillatory part tends weakly to zero.

Every bounded subsequence of $\alpha_h/h$ has a further subsequence with this positive error, also if some $\alpha_h=0$. Together with Section 1 this gives an exact mesh criterion for this experiment: strong convergence to the corresponding viscosity profiles as $h\to0$ holds if and only if $(1-b_h)/h\to\infty$. The proof does not assert this criterion for other shock speeds or general systems.
