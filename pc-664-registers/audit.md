# Internal audit of the four-charge construction

This is an internal check. It does not certify priority, formal proof acceptance or a review by an independent specialist.

## 1. Distinguishing the scopes

The [written question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-664) allows a specified family of charge sectors. We take one fixed tuple of charge values at all sizes. The local dimension, the arrows, the guard, the charge densities, the coupling and the charge values are independent of size. The microcanonical projector uses the full sector at that energy. No energy or momentum is used as a charge. The four integer generators act by particle-number phases and a nearest-neighbour bond-count phase. The individual link indicators need not commute with the Hamiltonian.

In particular this subspace has no local indistinguishability property imposed as a code condition. The projectors onto individual data letters distinguish different allowed product words perfectly. The number of states of any given weight is exponential, and the sector alone permits polarized inner registers. The active set has zero density of delimiters and heads, an important physical restriction. At fixed weight the kinetic bandwidth is $1/64$. The weight is a conserved quantity summed over in the reference, and no condition in the sector definition determines it. If only the three particle numbers were kept, or the entire Hilbert space used, the single-cycle proof would not apply.

The registered formal target names a specific Ising Hamiltonian. The [official run](check_output.txt) stopped for missing `Solution.lean`. It gives no mathematical check of the constructed chain.

## 2. Independent size check of the cycle

Use $\binom ab=0$ outside $0\le b\le a$ for $a\ge0$. With $b=\binom nw$ and $g(p,i)=p+1+(2i+1)(p-i+1)$, the count of oriented words starting at `S` is

$$
\begin{aligned}
K_{n,w}={}& b\left[2(n+1)2^n+2(2^{n+1}-1)+2(n+1)\right]\\
&+2\sum_{j=0}^{n}\sum_{i=0}^j\binom{n-j}{w-i}
+(n+1)+g(n,w)\\
&+\sum_{p=0}^{n-2}\sum_{i=0}^p\binom{n-p-2}{w-i-1}g(p,i).
\end{aligned}
$$

The first line counts `F,G`, then `C,R`, then `U,V`. The double sum counts the two scans recognizing the end of a sorted prefix, in opposite bit conventions. There are $n+1$ wrap states with `ki`. For a sorted prefix of length $p$ with $i$ ones the `hi` boundary has $p+1$ positions. For `r` the ones can be split in $i+1$ ways between `I` and `B1`, the zeros in $p-i+1$ ways between `L` and `A1`. For `m M` one of the ones is in `M`, leaving $i$ ways to split the others. This gives $g$. A pivot consumes one one and one zero. In the pivotless case use $g(n,w)$. These counts use the grammar alone. A different enumeration in [counts.py](counts.py) propagates over the adjacency matrix, keeping only the endpoint, number of heads and weight. [All 2,142 counts](counts.txt) agree for $2\le n\le64$.

## 3. Attempts to find additional states

- The direct graph enumeration in [exhaustive.py](exhaustive.py) starts from all compatible paths with a single head, independently of any initialization. It checks indegree and outdegree, inverse edges and weights, visits every oriented state once, and checks the displacement at closure, the phase count and entry times. [Actual output](exhaustive.txt) includes all weights from zero through $n$ on rings of 5 through 9 sites. For example, on the nine-site ring there are 75,596 oriented configurations and 680,364 configurations with translations.
- A separate local audit in [stars.py](stars.py) allows every word of radius three about a head. Every rule, together with both guard neighbours, fits in this window. Ignoring extension around the rest of the ring initially gave 72 exceptions among 22,599 windows. For example `A A A a E S D00` passes the one-sided checks. A data letter after `S` cannot reach the leftmost `A` without another head or delimiter. The independent completion test is reachability in the finite bond graph, retaining which delimiters are already used. It imposes no rule about what a proper algorithmic state should look like. Of the original windows 3,857 cannot close, including all 72 exceptions. [All 18,742 that close](stars.txt) have one incoming and one outgoing move. This check covers arbitrary lengths at least seven for the local assertion. It does not replace the proof that the permutation is transitive within each weight.
- For each of the 52 rules all $35^2$ exterior pairs are checked. [The counts](counts.txt) are 59,100 included and 4,600 excluded. The proof tables are parsed back and compared with the program by [tables.py](tables.py), including the list defining the energy weight and both phase powers. [Output](tables.txt).
- One must count **all positions** of the bad bond. If the wrap step left the origin fixed, phase cancellation averaged over positions would not follow for every eigenstate. The displacement test and the translation check in [quantum.py](quantum.py) target this failure.

## 4. Interference and resolution

The clock's weighted shift is diagonalized before taking its real part. The irrational total flux prevents an inverse pair in the root grid. Distinct bands are separated at every size. It would be insufficient to exhibit just one thermal eigenbasis of a degenerate Hamiltonian.

The hardest off-diagonal check is an outer-bit exchange with the inner data unchanged. For the two outer integers 1 and 2 and $y=4H$, the difference of the carry exponents in (6) is $H-2H=-H$. Replaying the moves with the `C` phase omitted makes this difference zero for every $H$. Hence the high-bit cancellation of this specific sum would be lost. This diagnostic alone does not determine whether a different argument works for the modified model.

The [wave tests](quantum.txt) use the first 144 binary digits of $\theta$, rational arithmetic for reducing angles modulo one, and ordinary floating point for exponentials. They check the two-way hopping equation on four complete cycles, translation phases and 120 high-bit sums with several head positions. In the proof the exact coupling and the finite-period obstruction are essential. The numerical tolerance is not an ETH error bound.

The [narrow-band construction](bands.md) tests the requirement of an exact eigenvector from the opposite direction. A smooth envelope with a zero derivative at the boundary is essential to the quadratic residual estimate at the dispersion edge. The numerical envelope checks cover five lengths. The projection estimate for the entire span follows analytically from disjoint support of residuals. Strong diagonal ETH gives no bound on the time required to remove these coherences.

## 5. Reproduction

From this directory, using Python 3.9 or later with assertions enabled, run the following. Only the standard library is required.

```sh
python3 -B tables.py
python3 -B counts.py
python3 -B stars.py
python3 -B quantum.py
python3 -B exhaustive.py
```

Each output has a file of the same stem ending in `.txt`. The final test is the most expensive. There is no use of a lower cutoff in eigenvector amplitudes, numerical extrapolation, or random sampling in the proof.

