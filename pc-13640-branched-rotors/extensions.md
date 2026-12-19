# Extensions and obstructions

## Blocks, and a two-terminal substitution

In a graph split at an articulation vertex, condition on the spin there. The integrals of invariant functions on each side are independent of this spin, by a common rotation of that side. The sides factorize for products of edge observables, including the normalization. Every monomial expectation here is nonnegative. Indeed one can expand each exponential in powers and integrate component by component. Odd coordinate moments vanish and even ones are nonnegative. Thus blockwise inequalities can be multiplied. A two-connected outerplanar block has a polygon boundary through all its vertices and noncrossing chords. On a bridge the sign follows even for arbitrary powers of the same overlap. Conditional on its magnitude $u$, the sign has mean $\tanh(Ju)$. The conditional means $u^a$ for even $a$ and $u^a\tanh(Ju)$ for odd $a$ are increasing. The conditional covariance is zero unless both powers are odd, in which case it is $u^{a+b}(1-\tanh^2(Ju))$.

An arbitrary ferromagnetic graph attached through two terminal spins has an invariant kernel depending on their dot product $t$. It has a series $\sum_{k\ge0} c_k t^k$ with $c_k\ge0$ and $\sum_k c_k<\infty$. To see this, expand each edge exponential and at each internal vertex of even degree $2m$ contract all component indices by the uniform spherical moment rule
$$
 \int x_{i_1}\cdots x_{i_{2m}}\,dx=
 \frac{\sum_{\text{pairings}}\prod_{\{a,b\}}\delta_{i_a i_b}}
 {4\cdot6\cdots(4+2m-2)}.
$$
The rule follows by separating radius and direction in a four-dimensional standard Gaussian. Odd moments vanish. Each closed component-index loop contributes four and each path gives either one or $t$. The absolute scalar series is bounded at $t=1$ by the integrated exponential with coinciding terminals. In Section 2 of the [proof](proof.md) this gives the nonnegative sequence $\sum_k c_k P^k\delta_0$. It can serve as a one-label weight anywhere in the boundary-only theorem. No monotonicity of that sequence is needed. If a label weight vanishes, multiply the passive kernel by $e^{\epsilon t}$ and let $\epsilon\downarrow0$ after the association argument. The extra positive edge makes every label positive since the zero label has positive mass. Thus interior complexity, including arbitrary clique size, is permitted in passive pieces on the perimeter. This substitution is not asserted for the unmarked descendants of a marked chord.

## Why the same proof does not give all powers everywhere

An active chord separating further marks changes the **two-label** factor $(T_J)_{ij}$ to $(P T_J)_{ij}$ even for power one. The ratio is not coordinatewise increasing. At $J=1/4$, use $T_J=I+\sum_{m\ge1}J^mP^m/m!$ and stochasticity. The ratio at $(0,1)$ is at least $(1-J)/J$ since $P_{01}=1$ and the denominator is at most $J/(1-J)$. At $(1,1)$ the ratio is at most $J/(1-J)$ since $P_{11}=0$ and the denominator is at least one. In particular the second value is smaller. Integrating an unmarked side first is essential in the stated chord argument.

There is a separate obstruction for overlapping products. If both observables use the same boundary edge to power one, the required insertion is $(P^2 k)_n/k_n$. Replacing it by $((Pk)_n/k_n)^2$ fails even as a pointwise lower bound on the former. At label one, $k_1=J/4+O(J^3)$, so the latter grows as $J^{-2}$ while the former stays bounded. This failure in a single summand says nothing by itself about the full covariance.

## Reproducible tests

[check.py](check.py) uses exact rational arithmetic. It integrates random monomials and all square-free degree-four monomials on a hexagon with central triangle $02,24,40$ by the spherical moment formula above, independently of the face recursion. It also compares mixed moments at nine positive rational couplings. To certify these tests let $M=18$, $S=\sum J_i$ and $\delta=\sum_i J_i^{M+1}/(M+1)!$. Replace each exponential by its degree-$M$ Taylor polynomial. Any of the four unnormalized integrals has magnitude at most $e^S$ in either version. Its error is at most $e^S\delta$ by telescoping the factors, since every measured monomial has magnitude at most one. The covariance numerator has error at most $4e^{2S}\delta\le4\cdot3^{10}\delta$ for the indicated couplings. The printed lower bounds have this allowance subtracted and are rounded down. Examples with overlapping factors and marks on both sides of a marked chord are outside the corresponding theorem. The finite checks certify only those individual values.
