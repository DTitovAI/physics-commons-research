# The two-thirds limit with eight settings and paired remote preparations

Research note for OpenPhysics-Bench Problem 82, 10 December 2026. The question asks for full two-qubit Bell data outside the local set at independent detector efficiency $33/50$. In the two families below the exact infimum of efficiencies permitting any violation, optimized over the entanglement parameter and over all Bell tests, is $2/3$. The general problem remains open. [Problem 82](https://openrsi.foundation/openrsi-physics/#task-frontier-eberhard-qubit)

## Two experiments

Write $q=h^2$, $0\le h\le1$, and prepare $(|00\rangle+q|11\rangle)/\sqrt{1+q^2}$. A complex slope $z$ names the plus ray $(z|0\rangle+|1\rangle)/\sqrt{1+|z|^2}$. The three recorded outcomes are plus, minus and miss, with independent, setting-independent erasure after each ideal binary measurement.

Choose two fixed slopes for Alice and two for Bob. In the first family both sides use $1,i$. In the asymmetric family Alice uses $(3+i)/4,(-2+5i)/4$ and Bob uses $(2-i)/3,1/5+i$. Alice also measures $0,h$ and, for each regular Bob slope $w$, the pair $q\bar w,-q/w$. Bob also measures $0,-h$ and the corresponding two slopes for each fixed Alice analyzer. This gives eight inputs per side. The paired slopes prepare opposite ideal outcomes of the distant analyzer conditional on a local plus. Loss events are retained. There are $8\cdot8\cdot3\cdot3=576$ reported probabilities.

**Two-thirds bound.** For both families, at every $0\le q\le1$, all 576 probabilities admit a local model at $\eta=2/3$. Thinning clicks independently gives a local model at every lower efficiency, including 66%. For any fixed $\eta>2/3$ sufficiently small positive $q$ already gives a violation on the first two inputs, as in Eberhard's construction. Thus the infimum across the family is sharp. A fixed nonzero $q$ can require a detector efficiency strictly higher than the infimum. [Eberhard, 1993](https://journals.aps.org/pra/abstract/10.1103/PhysRevA.47.R747)

**Fixed-state threshold in the weakly entangled range.** Denote $f(q)=2(1+q)/(3+q)$. For the certified range $0<q\le1/16$ the full behavior of each family is local exactly up to $f(q)$. Locality at equality is certified below. Above equality the first two settings have Clauser–Horne value

$$
\frac{q^2}{1+q^2}\left[\eta^2\left(1+\frac{2}{1+q}\right)-2\eta\right]>0
$$

above its local bound of zero. At $q=1/64$ the exact threshold is $130/193$ in both cases. For the asymmetric design the threshold formula also persists under small changes to the four fixed analyzers, as shown below.

## Exact certificates for continua

A deterministic strategy specifies an eight-letter word for each party with alphabet $0,1,2$ denoting plus, minus and miss. A nonnegative rational distribution over pairs of words gives a local table. In the stored compressed JSON files each record gives the two words and an exact positive rational weight. The procedure checks their weights sum to one and builds the entire cell table from these records.

To obtain intervals, clear a positive common denominator $D(h)$ of the target cell probabilities $P_{xyab}(h)$. Up to a constant one can take

$$
D(h)=(1+h^4)(3+h^2)^2(1+h^2)^2
\prod_{U\in\{A,B\}}\ \prod_{r\in S_U}(1+r h^4),
$$

where $S_U$ is the set of distinct squared moduli of that party's four variable paired slopes at $h=1$. The outer product uses one factor group for each party even when their groups coincide. To check the denominator, an ideal double-plus probability has numerator $|h^2+zw|^2$ and denominator $(1+h^4)(1+|z|^2)(1+|w|^2)$. The same denominators apply to the other click outcomes. The four ideal amplitudes are written independently in the verifier. The efficiencies used here are constant or $f(h^2)$, accounting for the factor $(3+h^2)^2$. The degree of $D$ is 20 in the first family and 44 in the asymmetric family. The cleared numerators have at most this degree. Indeed each cell is bounded as a rational function along the real half-line even when the algebraic continuation of $f$ exceeds one.

On an interval $h=L+(U-L)t$, $0\le t\le1$, expand $D(h)$ in Bernstein polynomials $B_{kd}(t)={d\choose k}t^k(1-t)^{d-k}$ with coefficients $b_k>0$. For every $k$ the certificates provide a local distribution $L_k$. The verifier checks the identities

$$
D(h)P_{xyab}(h)=\sum_{k=0}^d B_{kd}(t)b_k(L_k)_{xyab}
$$

at $d+1$ different rational nodes for **every** cell. Both sides are polynomials of degree at most $d$, so they agree throughout the interval. The weights $B_{kd}(t)b_k/D(h)$ are nonnegative and sum to one. This is the step that turns finite replay into a proof for continuously varying entanglement.

For the asymmetric two-thirds certificate the intervals are $[0,9/10]$ and $[9/10,1]$ in $h$. The indicated initial coefficients of a left subinterval reuse positive combinations of known local distributions from a larger interval. Specifically, at subdivision ratio $s$ the unnormalized coefficient at index $k$ is $\sum_{j=0}^k {k\choose j}s^j(1-s)^{k-j} b_j L_j$. Only the parent indices explicitly referenced in the manifest are needed. The independent polynomial-identity check also covers these inherited coefficients.

Run the following from this directory with standard Python. The certificate replay does not call an optimizer.

```sh
python3 -B verify_interval.py xy 1 --efficiency twothirds
python3 -B verify_interval.py complex 9/10 --efficiency twothirds
python3 -B verify_interval.py complex 1 --low 9/10 --efficiency twothirds
python3 -B verify_interval.py xy 1/4
python3 -B verify_interval.py complex 1/4
python3 -B verify_neighborhood.py
```

## Why the asymmetric finite threshold persists under perturbation

Use the 289 homogeneous moment coordinates formed by the tensor of the single-party coordinate lists $(1,A_{x,+},A_{x,?})$ and $(1,B_{y,+},B_{y,?})$, with both indicators for each of the eight inputs. At $\eta=f(q)$ the Clauser–Horne equality holds. Eleven further homogeneous equations express the two forbidden opposite click outcomes at the Schmidt axes, the forbidden double plus at the intermediate settings, and the two pairs of perfect preparations for each of the two analyzers on each arm. All twelve equations continue to hold when the fixed analyzers vary and the paired settings follow their definitions.

At the asymmetric sample $q=1/64$ the [rational distribution](model-complex-8-8x8-130_193.json) has 277 strictly positive weights. The twelve equation vectors have rank 12 and the strategy vectors have rank 277, as witnessed by reduction modulo the prime 1009. Every strategy is orthogonal to the twelve equations, so the strategy vectors span their common kernel over the reals. The coordinates in this basis are continuous and strictly positive at the example. They remain positive for sufficiently small changes in $q$ and in the four fixed complex analyzers. This proves local feasibility at $f(q)$ in a neighborhood within the paired construction. Its radius is not estimated here.

## A change of settings can help for a particular state

In the first family use Alice's slopes $0,1$ and Bob's $q,-q$ in the same Clauser–Horne expression. Its value, computed directly from the four Born probabilities and the two singles, is

$$
\frac{\eta q^2}{(1+q^2)^2}\,[4\eta-(3+q^2)].
$$

It is positive above $(3+q^2)/4$, which is below $f(q)$ for $\sqrt5-2<q<1$. For $q=1/4$, for instance, this Bell test needs efficiency above $49/64=76.5625\%$ and the original pair needs efficiency above $10/13\simeq76.9231\%$. At 76.7% the second test's exact gap is $8437/36125000$ while the first has negative gap. The global two-thirds bound for this eight-setting family still holds. The alternate test supplies an upper bound on the full fixed-state threshold in this last range.

The separate [analytical construction](proof.md) covers arbitrary finite numbers of regular and intermediate-scale settings near a product state. The paired experiments studied here also include settings on the microscopic scale $|z|\asymp q$, which is outside that analytical theorem's hypotheses.
