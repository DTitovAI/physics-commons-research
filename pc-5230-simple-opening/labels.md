# Recovering the order of the equal bonds

In the open chain, the $k$ ordered labels and $H$ vacancies of the main proof give a basis of weak compositions
$$
 h_0+\cdots+h_k=H,\qquad h_i\ge0.
$$
Write $P_j$ for the diagonal indicator of $h_j>0$, $A=\sum P_j$, and $T$ for unit nearest-neighbor transfers of one vacancy between consecutive gaps, with no multiplicity. Write $x_i=1$ for a positive (11) label and zero for a negative (00) label, $1\le i\le k$. The two other open diagonals are
$$
 B=\sum_{i=1}^k x_i P_i,\qquad C=\sum_{i=1}^k x_i P_{i-1}.
$$

We prove that on the mobile sectors $k,H\ge1$ the characteristic polynomials for different sectors are distinct as polynomials in the common parameters. Here and below all traces over a composition space use each basis vector once.

## 1. Recover the sizes

If two monic characteristic polynomials coincide, their dimensions and all traces of powers agree, including at specializations. Under the uniform distribution on compositions the probability of a given gap being nonempty is $H/(H+k)$ by subtracting one vacancy from that gap. The mean of $A$ and the mean diagonal of $T^2$ are therefore
$$
 (k+1)H/(H+k),\qquad 2kH/(H+k).
$$
The latter counts allowed directed transfers. Their ratio fixes $k$ and then the former fixes $H$.

## 2. A boundary response of the gap process

Set $M_j(r)=\mathrm{Tr}_H(P_j T^{2r})$ and $m=\lfloor k/2\rfloor$. The vectors $M(r)$ for $0\le r\le m$ span the reflection-symmetric vectors on $0,\ldots,k$. Indeed $M(0)$ is a positive constant. For $1\le r\le m$ we will show
$$
 M_j(r)=M_r(r)\quad(r\le j\le k-r),\qquad M_{r-1}(r)<M_r(r).
$$
Together with reflection this gives the claim by taking successive differences between neighboring entries up to the midpoint.

Here is a proof including the strict inequality at fixed $H$. Work in formal power series in a fugacity $z$ and edge variables $t_e$. For a vacancy-number preserving operator set
$$
 \langle O\rangle=(1-z)^{k+1}\sum_{H\ge0}z^H\mathrm{Tr}_H(O).
$$
This gives independent geometric initial occupations at the gaps, coefficientwise. With $T_e$ the two transfers across edge $e$ set
$$
 Z=\langle\exp(\sum_e t_e T_e)\rangle,\qquad
 G_j=\langle P_j\exp(\sum_e t_e T_e)\rangle/Z.
$$
A coefficient of $G_j$ using a nonempty edge set vanishes unless that set is connected to the mark $j$ and connected as a graph. To see this, keep only those edges and factor the two traces over disjoint components. Every used edge must occur at least twice, once each way, since a closed history on a path balances flow across each cut. This also holds after division by $Z$ by expanding its formal inverse.

Consequently terms of degree $2r$ can reach distance at most $r$. When all variables equal $t$, all marks at distances at least $r$ from both ends give identical coefficients through this degree. Comparing mark $r-1$ to mark $r$, the first missing contribution is the straight path of length $r$ to the left, each edge used twice. The right ends are far enough even when $k=2r$. All translated shorter supports have identical contributions. It remains to prove positivity of this missing coefficient after restoring $H$.

### The straight path coefficient

Consider the path oriented away from its marked endpoint. Differentiate twice in each of its $r$ edge variables and once in an auxiliary variable $u$ in
$$
 \log\langle(1+uP_j)\exp(\sum_e t_e T_e)\rangle
$$
at zero. The derivative in $u$ gives $G_j$. Regard the two occurrences of each edge as labeled. The expansion of the log gives the partition sum of products of block moments, with coefficient $(-1)^{b-1}(b-1)!$ for $b$ blocks. This follows by grouping the $b$ ordered factors in the power series for the logarithm. Every nonzero block moment contains both occurrences of each edge in that block, by flow balance. Thus the partitions are exactly partitions of the mark and the $r$ edge pairs, apart from zero terms.

For each pair assign one transfer in each direction, summing over both assignments. Average over one uniform total ordering of all labeled events, placing the mark at the initial time. This gives precisely the symmetrized block moments from the exponential, because the orders induced on disjoint blocks are independent uniform orders. For a fixed order and directions, the moment for a block is the product over gap sites of the geometric weights for the histories restricted to that block. Each site requires its initial occupancy to cover the largest running deficit, an integer $b\ge0$, with weight $z^b$. The mark alone requires one unit.

At an internal site there are just two incident edge pairs. Write its joint weight as the product of their separate weights plus the difference. At the marked endpoint do the same for the mark and the first pair. Each difference is zero or
$$
 z^b(1-z).
$$
In fact an edge pair at a site has one arrival and one departure. A separate requirement is zero or one. The joint requirement cannot exceed their sum or be smaller by more than one. When both separate requirements equal one the first event is necessarily a departure. At the mark the joint requirement is the maximum of one and the separate edge requirement.

Only the term using the difference at **every** contact survives the partition sum. Explicitly, picking a difference requires its two factors to belong to the same block. The possible contacts form a path on the mark and the edge pairs. For a chosen subset of contacts sum the partition coefficients over all coarsenings of its connected components. With $c$ components that sum is $\sum_b {c\brace b}(-1)^{b-1}(b-1)!$, equal to zero for $c>1$ and one for $c=1$, as follows by expanding $\log(\exp x)=x$. The unmarked far endpoint supplies a single weight. Thus each surviving contribution is a positive multiple of $z^\ell(1-z)^r$ for some $\ell\ge0$. Sending a vacancy all the way out and back contributes $z(1-z)^r$, since the marked site needs one initial unit and the internal sites use the unit just received.

To return to $\mathrm{Tr}_H(P_j\exp(tT))$ multiply by $Z(1-z)^{-(k+1)}$ and take $[z^H]$. Lower-degree coefficients agree for the two marks, so only the constant term of $Z$ in $t$, namely one, enters their first difference. Since $r\le k/2$, each surviving contribution has nonnegative coefficients after this multiplication and the out-and-back contribution is strictly positive at every $H\ge1$. Restoring the positive factorials gives the stated inequalities.

## 3. Recover the signs

Differentiate $\mathrm{Tr}(T+sB)^{2r+1}$ and the analogous expression for $C$ at $s=0$, using cyclicity. Equality of characteristic polynomials forces the two shifted vectors of bit differences to be orthogonal to every $M(r)$. Put $v_i=x_i-x'_i$ and $v_0=v_{k+1}=0$. By Section 2 both $(v_0,\ldots,v_k)$ and $(v_1,\ldots,v_{k+1})$ are antisymmetric. This forces $v_1=0$ and $v_{i+2}=v_i$ for $0\le i\le k-1$, hence all differences vanish. This also covers $k=1$. The signs, $k$ and $H$ completely specify the sector.

The argument needs both orientations. A single symmetric test could leave a reversal ambiguity. It also requires only traces of specializations, with no assumption that every such specialization has simple spectrum.
