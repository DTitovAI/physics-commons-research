# Checks of the hypotheses and their limits

## 1. A regime where (1) applies on the Wilson lattice

This is an application of the section estimate already in [YM-E9, §§1–3 and 6](https://raw.githubusercontent.com/DTitovAI/physics-commons-research/ba5938d7b70adecfe60c049269c734fa6e3a7fb9/pc-141-ym-e9-ordered-pairings/sections.md). The small-coefficient mixing estimate is included for context. It is not a new mixing theorem.

Fix $0\le b\le1/36$, take $s\ge8$ a multiple of four and $n=s/4$. On the Wilson torus with sides $2n,s,s,s$, let $P$ be the law of two complete spatial slices at times 0 and $n$. Write $q=18b$. Changing a neighboring link changes the unnormalized one-link log weight by at most $2b$ per incident common plaquette. Under linear interpolation of the two log weights, the derivative of any event probability is a covariance of an indicator with the difference of log weights. The indicator has standard deviation at most $1/2$, so the conditional total variation influence is at most $b$ per common plaquette. Each link sees six plaquettes with three other links each, giving row sums bounded by $q$.

Fix the first slice in two ways and start from any coupling of the corresponding conditional measures. At each step resample a uniformly chosen free link by maximal coupling of its two one-link conditional laws. Both marginals stay stationary. Let $p^j$ be the vector of mismatch probabilities after step $j$, let $m_0$ be the number of free links, let $C$ be the free-link influence matrix and $r$ the vector of summed influences from the fixed links. Changing neighbors one at a time gives

```math
p^{j+1}\le (1-1/m_0)p^j+(C p^j+r)/m_0.
```

The linear part contracts in maximum norm since $C\mathbf1+r\le q\mathbf1$ with $q<1$. Thus $\limsup_j p^j\le\sum_{k\ge0}C^kr$ entrywise. A path from the second slice to the fixed first one uses at least $n$ steps. Starting times change by at most one across a common plaquette in the periodic metric. The sum of weights of paths of length $l$ starting from any link is at most $q^l$. Take a union bound over the second slice and average over values on the first. This gives

```math
\|P-P_1\otimes P_2\|_{\rm TV}\le\delta=3s^3 q^{s/4}/(1-q).
```

With normalized Haar measure on each slice, the pointwise square root of the joint density is the nonnegative kernel of $T^n/\sqrt{Z(2n,s,s,s)}$, by gluing two reflected slabs. Its affinity with the product of the marginal laws is at least $1-\delta$, by bounding the geometric mean below by the pointwise minimum of the two densities. The square roots of the marginal densities are unit vectors. Hence the affinity is at most the norm of this operator. For $\delta<1$, the top eigenvalue of $T^{2n}/Z(2n,s,s,s)$ is at least $(1-\delta)^2$. Its purity is at least $(1-\delta)^4$, so

```math
d_s\le-4\log(1-\delta)\le4\delta/(1-\delta).
```

At $s=160$ and $q=1/2$ this upper bound is below $0.000090<1/676$, and it decays exponentially up to the polynomial factor. For any fixed bounded local word, the moment factor in [equation (1)](proof.md) stays bounded. Comparing all larger sides to a common such $s$ gives convergence over all integer sides at fixed spacing and fixed action. The growing bare coefficient of D6 lies outside this regime.

## 2. A sign check for the response

On a twelve-spin periodic zero-field Ising chain write $u=\tanh b$. Use the two bond variables at indices $-3,2$ with respective factors $1+2u,2-u$. The product of all bond variables is 1. Summing the allowed bond configurations, or using the two transfer eigenvalues, gives the expectation of a product of $j$ distinct bonds as $(u^j+u^{12-j})/(1+u^{12})$. Hence the scaled covariance is

```math
(1+2u)(2-u)u^{10}(1-u^2)^2/(1+u^{12})^2.
```

The [enumeration](test_transport.py) checks the derivative against the four terms behind [equation (5)](transport.md). At $u=4/5$ the derivative is positive, while differentiating just the probes would give a negative number.

## 3. Why the volume dependence of the action matters

Use a one-dimensional zero-field Ising chain of length $4pN$ and spacing $1/N$. Set $b_{N,p}=\tfrac12\log N+c_p$, with $c_p=0$ for even $p$ and $c_p=\tfrac12\log2$ for odd $p$. Both sequences have the same leading logarithmic coefficient. Writing $u=\tanh b_{N,p}$,

```math
u^N=\left(\frac{1-e^{-2c_p}/N}{1+e^{-2c_p}/N}\right)^N
 \longrightarrow z_p=\exp(-2e^{-2c_p}).
```

Spins have zero mean. By the two transfer eigenvalues, after mesh removal the covariance at physical distance one is $(z_p+z_p^{4p-1})/(1+z_p^{4p})$, with two subsequential limits $e^{-2}$ and $e^{-1}$. Yet the corresponding half-period defect $2\log(1+z_p^{2p})-\log(1+z_p^{4p})$ tends to zero along the entire volume sequence. This example concerns the logic of fixed-action transfer estimates. It does not satisfy the four-dimensional Wilson assumptions and makes no counterclaim to YM-D10.
