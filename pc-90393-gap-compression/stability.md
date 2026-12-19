# The full force and a matching residual scale

Use the definitions and estimates of [the main proof](proof.md). There are absolute $A,B,c>0$ such that for any real matrix $T$ whose columns have cyclic total variation at most $V$, and every zero-sum $v$,
$$
 \log N\ge A(1+V)e^{B L}
 \quad\Longrightarrow\quad
 \|(G-T)v\|_2\ge c N e^{-B L}\|v\|_2. \tag{7}
$$
No symmetry of the sites or the perturbation is needed for this estimate. The sampled sine difference $T=CS^t-SC^t$ has $V\le4$ for any ordered sites. In particular the original $F$ satisfies the bound, up to the irrelevant overall sign. This gives another route to (1).

## A variation estimate

For a column $y$ of variation at most $V$, its normalized discrete Fourier coefficients at frequencies $k=1,\ldots,(N-1)/2$ and their negatives have modulus at most $V/(2N\sin(\pi k/N))\le V/(4k)$ by taking one cyclic difference. The constant mode is killed by $H_0$. In the notation of [the regular inverse lemma](regular.md), $J(1-\cos(2\pi k/N))\ge c_0\log N$ for $1\le k\le\sqrt N$ and $N$ sufficiently large, by integrating from $2\pi/\sqrt N$ to 1. On the rest of the range $J\ge c_0$. Hence
$$
 \|H_0 y\|_\infty \le C_* V
 \left(\sum_{k\le\sqrt N}\frac{N}{k^2\log N}
 +\sum_{\sqrt N<k\le N/4}\frac N{k^2}
 +\sum_{N/4<k<N/2}\frac1{N/2-k}\right)
 \le C' V N/\log N .
$$
Here the last sum starts a half step away from the singular endpoint because $N$ is odd. The estimates are stated for large $N$, which suffices in (7). By $H=H_0-HEH_0$ and (3), (6),
$\|H y\|_\infty\le C_*e^{C_* L} V N/\log N$. Bounding the operator norm by $N$ times the maximum entry gives $\|h^2HT\|_{2\to2}\le C_*e^{C_*L}V/\log N$. Choose the constants in (7) to make this at most $1/2$. Now
$$
 h^2H(G-T)v=v-h^2HTv,
$$
and (3) proves (7).

## Reflection and sharpness

For reflection permutation $\sigma$, $v=(p-\sigma p)/2$ has zero sum and $\|v\|_1=D$ when $\sum p_i=1$. Since $F\sigma=-\sigma F$, one has $Fv=(Fp+\sigma Fp)/2$, so
$$
 \|Fp\|_2\ge\|Fv\|_2\ge cN e^{-B L}\|v\|_2
 \ge c\sqrt N e^{-B L}D . \tag{8}
$$

To see the sharp power when $L$ is bounded, use first the regular sites $hj$, $j=0,\ldots,N-1$. Set $n=(N-1)/2$ and $p_j=(1+\tfrac12\sin(nhj))/N$. These are positive, of ratio at most three, and $D=(2N)^{-1}\sum_j|\sin(nhj)|\ge1/4$ since $|\sin|\ge\sin^2$. The sine perturbation in $F$ kills this mode and the constant for $N\ge5$. The pure matrix kills the constant and its multiplier at $n$ has modulus at most $C_*N$, using $\sin(nh)=O(1/N)$ and $J(1-\cos(nh))\le\int_0^\infty x/\cosh x\,dx$. Thus $\|Fp\|_2=O(\sqrt N)$.

Move the two sites at $\pm h$ to $\pm(h+N^{-4})$ and leave the weights fixed. There is exactly one site between two consecutive largest gaps, the site at zero, so the only nonidentity symmetry is the prescribed reflection. The two shortened gaps give $L=O(N^{-3})$. All off-diagonal derivatives of the scalar force during this motion are $O(N^3)$, by the explicit kernel and minimum separation, so each entry changes by $O(N^{-1})$. With total mass one, the change in the residual has norm $O(N^{-1/2})$. This proves sharpness on the stipulated geometries. These are examples of approximate inputs for comparison of scales. They do not solve the equilibrium equations.

## Relation to a concurrent result

[The stability appendix to #3587](https://github.com/bochencs/pc90393-odd-coorbital-ring-asymmetry-obstruction/blob/36bcf564c95f6c79e909e2aeb908c71117311364/STABILITY.md) gives a lower bound of order $D N^{-3/2}\log N$ for fixed mass ratio and arbitrary spacings. For bounded $L$, (8) has order $D\sqrt N$ and needs no ratio bound. Only the overlap of the hypotheses permits direct comparison.
