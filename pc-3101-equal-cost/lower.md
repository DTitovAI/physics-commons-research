# A weighted terminal site attains the upper power

This is a realization within [the model of the upper theorem](proof.md). The depth-one expander and the $1/3$ thermal lower exponent are due to [Anshu, Balasubramanian, Haferkamp, Harrow and Tan (ABHHT)](https://arxiv.org/abs/2609.01605), Theorem 2.2 and §3.2. We use their expander theorem as an external mathematical input. We give the clock, its all-sector gap proof and the thermal reduction here so that the lower example is covered by exactly the same two-site model as our upper bound.

## Gates and chain

Take $6n$ qubits per arm. The 16 real involutions on a ring from ABHHT Theorem 2.2 at $s=2n$ are denoted by $U_i$ for $2\le i\le17$, and $U_1=I$. Each is a product of disjoint Pauli or CNOT gates. For the normalized maximally entangled data vector $\Omega$, their constant-gap property gives
$$
 \frac1{16}\sum_{i=2}^{17} (I-U_i\otimes U_i)
 \ \ge\ \Delta (I-|\Omega\rangle\langle\Omega|),\qquad \Delta>0
$$
uniformly in size. We only need the one-sided inequality. Group consecutive triples of qubits in the ring, then pair triples $j,2n+1-j$ into site $j$ of the arm. In (2.1)–(2.6) of ABHHT all gates are internal to a triple or between consecutive triples cyclically. After folding, all are internal or nearest-neighbor. Assign internal gates to any incident bond. Multiplying each label's assigned gates on each bond gives $U_{ji}$, and the ordered product is $U_i$ because the gates in a layer are disjoint. The data dimension per site is 64.

Use unit mismatch and endpoint penalties from §1 of the proof, an initial color test $I-|+\rangle\langle+|$ with $|+\rangle=m^{-1/2}\sum_i|i\rangle$ and $m=17$, and the same gates on both arms. All $a_j=b_j=1$ except $b_{n-1}=n^{-1/2}$. The two-site contact on terminal colors is the projection
$$
 V=\tfrac12\sum_{i=2}^m (|1,i\rangle-|i,1\rangle)
                       (\langle1,i|-\langle i,1|),
$$
extended by zero. Each propagation term has norm at most 2 since the color blocks have orthogonal ranges. Each bond mismatch and boundary test has norm at most one. Divide the total Hamiltonian by 16 to meet the strength requirement, allowing the onsite terms to be placed on incident bonds. In the spectral proof below use the unscaled units.

## Gap and entropy

Sectors with a mismatched bond or a wrong endpoint bit cost at least 1. The remaining sector has one head per arm on a path of length $n$. In the gauge of §2 the unnormalized weights of the scalar zero vector are $w_j=1$ for $j<n$, $w_n=\sqrt n$. Its squared norm is $2n-1$. With amplitudes $w_j y_j$ the propagation form is exactly $\sum_{j<n}|y_j-y_{j+1}|^2$. This is why no padding sites are required.

For any scalar sequence,
$$
 \sum_j w_j^2 |y_j-y_1|^2\le (2n-1)(n-1)\sum_{j<n}|y_j-y_{j+1}|^2.
$$
In the $+$ color the variance about the weighted mean is no larger. In every orthogonal color the initial penalty $|y_1|^2$ controls the remaining constant part, by $|y_j|^2\le2|y_j-y_1|^2+2|y_1|^2$. Thus the decoupled Hamiltonian $H_0$ has gap at least $c/n^2$. Its ground space is the product of the normalized clock histories in the $+$ colors with arbitrary joint data in the gauge. Let $P$ project onto it.

On that subspace the compressed contact, identified with a data operator, has expectation on a unit vector $\phi$ equal to
$$
 \frac{p^2}{2m^2}\sum_{i=2}^m
 \|(I\otimes U_i-U_i\otimes I)\phi\|^2,\qquad p=n/(2n-1).
$$
Each real involution is Hermitian. The expander estimate therefore gives a size-independent lower bound $c_0=4\Delta/m^2$ on the complement of $\Omega$ in $P$, with zero on $\Omega$. Undoing the gauge uses a unitary separately on each arm. Thus the unique ground vector has entropy $6n\log2$ across the central bond.

For completeness, decompose any vector orthogonal to this ground vector as $x+y$ in $P$ and $P^\perp$. Then
$\sqrt{c_0}\|x\|\le\|\sqrt V(x+y)\|+\|y\|$.
Combining its square with $H_0\ge(c/n^2)(I-P)$ gives the claimed $\Omega(n^{-2})$ lower gap also with the contact. The smooth-color test in §3 of [proof.md](proof.md) at the lowest scalar eigenvector gives a matching upper gap: choose the data vector in the kernel of the one linear overlap with the coupled ground vector. The data dimension is larger than one.

After the fixed rescaling the gap is still at least $c'/n^2$. The dimension is $D_n=[64(m+2)]^{2n}$. The excited Gibbs probability is at most $D_n e^{-\beta c'/n^2}$. At $\beta=K n^3$ for a sufficiently large constant $K$ it vanishes exponentially. The trace distance to the ground state is this probability. The finite-dimensional entropy continuity inequality $|\Delta S|\le h_2(t)+t\log(D_n-1)$, applied to the joint state and the two marginals, gives mutual information $12n\log2-o(1)$. This proves sharpness.

## Scope of the comparison

The witness uses the expander and the contact of ABHHT, with a weighted final edge replacing the extra clock tail. We did not assume that projecting a clock to its intended words preserves its Gibbs state. In particular, if the last backward hop of (3.13) is used literally without a tail guard on $\ast^{n-1} i\,\ast 0\cdots$, it produces $\ast^{n-2} i\,0\,\ast 0\cdots$ with nonzero amplitude, outside (3.4). A conditional guard would be a different operator. Our shortened clock has no such tail. The result here depends on their expander theorem, independently of this notation issue in their subsequent clock application. No upper bound for an arbitrary other implementation of the same gates is inferred.
