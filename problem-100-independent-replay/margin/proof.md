# Sharp loss for pure stabilizer branches that do not route an input

This supplement uses the definitions and graph coverage of the
[original proof](../proof.md) and its [certificate](../certificate.md).

## The sharp margin

Let \(1\le n\le9\) and take independent qutrits in
\(\rho_{\epsilon_i}=(1-\epsilon_i)|S\rangle\langle S|+\epsilon_i I/3\)
with \(1/3\le\epsilon_i\le1\), where
\(|S\rangle=(|1\rangle-|2\rangle)/\sqrt2\).
Consider a nonzero pure stabilizer Choi term with one output qutrit,
including any final Clifford. Exclude a product across the output cut
and exclude terms routing one input. Routing means the Kraus operator
is proportional, up to input permutations, to \(U\otimes\langle\phi|\)
for a one-site Clifford \(U\) and a stabilizer state on the remaining
inputs.

The exact uniform maximum of the squared Strange fidelity is
\[
 \boxed{\,F_{\max}=\frac{599}{774}
                  =\frac79-\frac1{258}\,}.
\]
In particular the loss is at least \(1/258\), approximately \(0.003876\).
The maximum is attained at nine inputs. With fewer than nine inputs
the certified inequality is strict for every term in the specified
class. At one input this class is empty.

## Reduction to the endpoint

Write \(\rho=\rho_{1/3}\). Each allowed input is a positive mixture
of the endpoint and its Weyl conjugates, since the Weyl average of
\(\rho\) is \(I/3\). Explicitly the coefficient on the endpoint before
adding the uniform Weyl mixture is \(3(1-\epsilon_i)/2\). The product
decomposition may be absorbed term by term into the input of the Kraus
operator. Composition with a tensor product of input Paulis acts by
local transposed Paulis on its Choi vector. It preserves purity,
stabilizer form and both exclusions in the theorem, in both directions.
Output Clifford corrections have the same invariance. All input states
are full rank, so postselection on any nonzero term simply reweights
the mixture by positive probabilities. A uniform endpoint inequality
therefore holds on the whole interval, including noise one.

## Testing a smaller ceiling

Set \(T=599/774\). The four zero-eigenphase outcomes for the output
Pauli directions sum in probability to \(2-2F\), by the parity identity
of the original proof. If \(F\ge T\), one such probability is at most
\((1-T)/2=175/1548\). Take that outcome to the computational zero by a
centered Clifford. The original Choi reduction selects a line
\(a,b=a+u,c=a-u\), \(u\ne0\), in an input graph stabilizer basis.
Write \(A=w_a,B=w_b,C=w_c\) for its positive diagonal entries in scale
\(9^n\), and \(M\) for its scaled \(c,b\) matrix element. Thus
\[
 \frac{A}{A+B+C}\le\frac{175}{1548},
 \qquad
 F\le\frac{B+C+2|M|}{2(A+B+C)}.
\]
Consequently the necessary filter and sufficient inequality are
\[
 1373 A\le175(B+C), \qquad
 \Delta=(599A+212(B+C))^2-774^2|M|^2\ge0. \tag{1}
\]
The second comparison is equivalent to the upper bound on the
right-hand side of the fidelity estimate being at most \(T\).

For a graph with several components, restrict \(u\) to each component.
A zero restriction contributes the same positive factor to \(A,B,C\)
and \(|M|\) and can be discarded. If there is only one active component
and it is a singleton, the other conditional graph vectors coincide
up to phases. The Choi vector factors into the common spectator state
and a maximally entangled stabilizer pair. This is precisely a routing
term, as shown in the original equality argument. We may exclude this
case for every line, independently of the noise or of equality at
the previous ceiling. A singleton **is** retained when another
component is active.

## Exact finite certificate

[check.cpp](check.cpp) uses the original connected graph representatives,
the sign symmetries and the integer Fourier routine of
[kernel.h](../kernel.h). The original extension proof and orbit count
apply unchanged. The test uses the full tuple \((A,B,C,|M|^2)\).
The squared norm is an integer in these units.

For connected sizes two through eight every line is tested up to the
two signs. For order nine the first part of (1) applies. Choose
\(B\ge C\), breaking ties by the smaller label. It is necessary that
\(350B\ge1373A\). This allows the descending weight scan to stop when
\(350B<1373A\), after checking the exact filter for \(c=-a-b\) on
every candidate. Of 17,589 connected order-nine graphs, 2,318 pass
\(350\max w\ge1373\min w\). A separate [count.cpp](count.cpp) loop
without identifying opposite centers gives 247,311,389 lines, including
3,131 fixed by center reversal. This gives 123,657,260 after the
reversal, as observed by the main check.

| Active order | Lines tested for (1) | Minimum integer gap | Tuples retained for products |
|---:|---:|---:|---:|
|1| — | — |1|
|2|20|57,392,640|1|
|3|182|267,911,424|3|
|4|4,920|1,467,960,813|11|
|5|73,810|14,692,515,840|24|
|6|2,790,060|68,585,324,544|33|
|7|87,289,166|578,006,876,160|148|
|8|7,091,947,120|2,991,286,561,005|1,246|
|9|123,657,260|53,671,605,829,632| — |

For disconnected graphs the normalized coherence
\(\mu=|M|/\sqrt{BC}\) multiplies. If its product is at most
\(2T-1=212/387\), then
\[
 774|M|\le424\sqrt{BC}\le212(B+C)<599A+212(B+C).
\]
The computation verifies the original coherence caps
\[
 \mu\le K_m/1000,\qquad
 (K_1,\ldots,K_8)=(750,686,750,834,893,955,972,989)
\]
on all connected lines, including the singleton. Enumerating the 67
nondecreasing sequences of at least three positive orders with total
at most nine gives a maximum product of caps \(2187/4000<212/387\), at orders \(1,1,7\).

For two active components, let
\(K_*=\max_{1\le j\le9-m}K_j\) for a component of order \(m\). For
the product to reach \(212/387\), this component must satisfy
\[
 387^2 K_*^2 |M|^2\ge212^2 10^6 BC .
\]
The preliminary condition \(4|M|^2\ge BC\) is also necessary since
\(212/387>1/2\) and every cap is at most one. Sort each retained tuple's
two noncentral entries, remove duplicate tuples, and multiply the tuples
coordinatewise for every size pair with sum at most nine. Check both
possible relative orders of the noncentral entries. Of 4,570 such tests,
none has negative gap. Two have zero gap, both for sizes one and eight.
All other products and all connected cases of interest are strict.
This establishes the claimed upper bound.

The original Fourier bound \(5^n\) on each scaled magnitude gives
\[
 (599 A+212(B+C))^2\le(1023\cdot5^9)^2<4\cdot10^{18},
 \qquad 774^2 |M|^2\le774^2 5^{18}<4\cdot10^{18}.
\]
The difference and its two terms fit in signed 64 bits.
The large retention comparisons and the products of at most nine caps
use signed 128-bit integers. The filter multiplies \(A\) by 1373 after
promotion to signed 64 bits. Its other 32-bit products are bounded by
\(350\cdot5^9<2^{31}\). No floating-point comparison enters the proof.

## A pure branch attaining the bound

Use the first input as output and denote its clock operator by \(Z\).
On the other eight sites postselect the seven computational linear
relations that restrict the strings to
\[
 v_x=(x,x,x,x,x+1,x+1,x+1,x+1),\qquad x\in\mathbb F_3 .
\]
For example, subtract the first label of the eight from each of the
other seven and require three zeros and four ones. Keep \(x\) coherent,
apply the controlled phase \(Z^{x-1}\) on the output, and postselect
the uniform Fourier outcome on \(x\). These are Clifford operations and
Pauli projections. The one resulting Kraus operator is
\[
 K=\frac1{\sqrt3}\sum_{x=0}^2 Z^{x-1}\otimes\langle v_x|.
\]
A single Kraus operator has a pure Choi vector. On the first input
and output its three vectorized clocks are orthogonal maximally
entangled vectors. Tracing the eight-site reference factors gives
a rank-three mixture on that pair, excluding routing of the first
input. For example, on the fixed ancillary basis string \(v_1\) the
first input passes unchanged up to a scalar. Varying that input then
changes the output, which excludes a product at the output and routing
any of the other inputs. Thus the branch meets both structural conditions.

At the common endpoint
\[
 9\rho=\begin{pmatrix}1&0&0\\0&4&-3\\0&-3&4\end{pmatrix}.
\]
The restriction of \((9\rho)^{\otimes8}\) to the three strings is
\(\operatorname{diag}(256,65536,256)\). For two distinct labels, one
of the two groups of four coordinates has a zero in just one string,
so every off-diagonal entry vanishes. The success probability is
\(22016/9^8>0\). The normalized output is a mixture of the three phase
shifts with probabilities \(1/258,128/129,1/258\), respectively.
Their fidelities are \(5/18,7/9,5/18\). This gives
\[
 F=\frac{128}{129}\frac79+\frac1{129}\frac5{18}
   =\frac{599}{774}.
\]
The [exact witness check](witness.py) computes these quantities
directly. The construction and upper bound coincide.

## What the margin implies for mixtures

In a normalized postselected mixture of pure stabilizer Choi terms,
let \(p\) be the posterior weight of terms that do not route an input,
including product terms. Product terms have fidelity at most \(1/2\).
Using \(7/9\) on routing terms and the present bound on the rest gives
\(F\le7/9-p/258\). Hence \(p\le258(7/9-F)\) in every such decomposition.
One cannot impose the full gap on a mixture allowed to have arbitrarily
large routing weight.

## Reproduction

From the enclosing directory containing the original scientific package,
run the original reproduction script to regenerate the graph catalogue
if desired, then run

```sh
./margin/reproduce.sh
```

The supplementary script checks the original scientific digests, tests
the explicit witness, independently counts the filter, and reruns
all margin inequalities using the original graph data. It uses Python 3
with the standard library and the same C++17 compiler assumptions as
the original certificate. The [output](check.txt) lists every size and
pair count. The [fresh run](reproduction.txt) also records the separate
filter count. The exploration used to locate the candidate is unnecessary
for verification.
