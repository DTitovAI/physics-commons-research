# Checks and limitations

## Shared link

The primary control in [submission/witness.json](submission/witness.json) includes the same dense link in both polynomials. The cross matrix is $(1,2)^t(1,3)/64$, and each internal pair also has weight $1/64$. See [the shared-link proof](shared.md). For dimension three the two internal overlaps are uniform on $[-1,1]$ before tilting. Conditional on their values $x,y$ the full link is distributed as $\sqrt{(5+4x)(10+6y)}\,t$ for $t$ uniform on $[-1,1]$ under the reference law. Thus a second computation uses only three scalar integrals. For Taylor order 13, link exponent $h$ from the expansion and $u$ from the probes, odd $h+u$ gives zero. Otherwise multiply by
$(5+4x)^{(h+u)/2}(10+6y)^{(h+u)/2}/(h+u+1)$
before integrating $x,y$. Normalize the observables by $12$ each. This is implemented in [shared_test.py](shared_test.py). It recovers all four truncated integrals within the rounded endpoints of the official program and gives a covariance near $0.010577528644093852$. See [exact fractions](shared_test.txt) and [the full program verdict](check_output.txt). It is positive. No negative witness was found.

The test would not justify taking the two falling factorials separately. For the first common even total power 2 and one insertion on either side the true joint falling factorial is 2, whereas multiplying the two separate ones gives 4. This is why the proof compares the masses as well as the normalized count measures.

## Sharp low-temperature orders by an independent integral

For the chain with $m=2,3,4$ layers of two spins and unit cross weights, take $n=3$ and set $r_i=\sqrt{(1+x_i)/2}$. Under the reference distribution, $r_i$ has density $2r_i$. The link average is
$\sinh(4r_ir_{i+1}/q)/(4r_ir_{i+1}/q)$.
In a small neighborhood of the aligned end the negative exponential is negligible. Outside it, the original integral is exponentially smaller by the energy gap. Set $r_i=1-qz_i$ and let $d_i$ be the degree in the chain of layers. After removing common factors use independent exponentials of rates $4d_i$ on the $z_i$, with correction
$$
 \prod_i(1-qz_i)^{1-d_i}\ \exp(4q\sum_i z_i z_{i+1}).
$$
For expansion restrict the $z_i$ first to a sufficiently large multiple of $\log(1/q)$ inside the original domain. The bound $1-r_ir_j\ge ((1-r_i)+(1-r_j))/2$ controls the tails, and the polynomial Taylor coefficients extend to the positive orthant. This is an asymptotic expansion, not integration of the unexpanded correction on that orthant. Each end overlap minus one is $-4qz+2q^2 z^2$. The rational calculation in [check.py](check.py) expands the covariance numerator using exponential moments. The remaining partition function starts at one, so the first nonzero term is also the leading term of the covariance.

| Layers | First nonzero term | Actual coupling per edge for the separate finite check | Official interval |
|---|---|---|---|
| 2 | $q^3/4$ | $1/64$ | [positive](controls/chain2.json) |
| 3 | $q^4/64$ | $1/64$ | [positive](controls/chain3.json) |
| 4 | $q^5/1024$ | $1/1024$ | [positive](controls/chain4.json) |

The finite run uses small couplings deliberately so that the rigorous tails fit the program limits. The $1/32$ example in the finite theorem is a different parameter choice. The additional [unequal test](controls/unequal.json) uses odd and even internal powers on two pairs with no internal couplings. All four supplementary verdicts are L2 with zero points. See [arithmetic output](checks.txt).

## Separate counterexample search

[screen.py](screen.py) computes all 209 nonconstant monomials of degree through four on the six overlaps of four sites. It covers all 21,945 unordered pairs with repetition per model. It uses dimensions 3, 5 and 11 and two fully positive coupling lists in lexicographic order, $(1,2,4,3,1,5)/128$ and $(3,5,1,2,7,1)/128$. These are outside the factorized cross-link condition for the partition $(0,1),(2,3)$.

Moments use the sphere pairing recursion with a common integer scale. At order 11 the maximum degree including the probes is 19. Each nonzero free moment has even site degrees, each at most 18. Every pairing step at a site reduces its degree by two and no step increases any site's degree. Hence $\prod_{j=0}^8(n+2j)^4$ clears the denominators, and the code checks every division. Homogeneous Hamiltonian powers use memoization. All four integrals have nonnegative series coefficients and a shared tail bound $3^{\lceil S\rceil}S^{12}/12!$ with $S$ the sum of the couplings. The sign tests are integer comparisons before conversion of a diagnostic number to decimal. [All 131,670 lower bounds](screen.txt) were positive. This is an internal finite search. Only the five individual controls above were run by the benchmark checker.

## Scope audit

The finite theorem uses a forest on pairs, independently tilted link directions conditional on overlaps, and full rank-one link sums. A cycle between the pairs can destroy conditional independence. An individual component of a dense cross link is not covered by the inequality for the sum. The separate cold theorem uses connected positive support and a fixed ray. When both early coefficients vanish its two boundary sets can be disjoint. Counting their sites is the step that exhausts the available vertices at eight. The fifth-order example checks exactly this degeneracy. An arbitrary disconnected system with probes crossing its components is outside the cold claim. Neither a positive test nor the asymptotic proves positivity for every admissible instance.
