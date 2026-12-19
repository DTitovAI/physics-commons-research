# A separation test for local versus joint measurements

This is a circuit diagnostic at infinite temperature. It does not realize a time-independent chaotic thermal Hamiltonian or a contour splitting.

## Two encoders

Use qubits. Site zero is the input. Keep a single mixed control qubit near it. All other chain sites start maximally mixed, with their purifiers outside the chain as in the bare experiment. At observation step $n$ put a pair $T$ of target qubits at radius $n+O(1)$, and two more disjoint pairs $L,D$ on the left and right at radius $2n+O(1)$. Arrange a controlled Clifford encoding, specified by the following extra sets in addition to the common $T$.

| Encoder | Control zero | Control one |
|---|---|---|
| A | empty | $L\cup D$ |
| B | $L$ | $D$ |

For the chosen full set $S$ of targets, perform CNOTs from the input to all of $S$ followed by CNOTs from all of $S$ to the input. Because $|S|$ is even the input $X,Z$ become $X_0\prod_{j\in S}X_j$ and $Z_0\prod_{j\in S} Z_j$. Their product determines the image of $Y$. The control is unchanged. All these gates can be performed initially in a fixed neighborhood, then the targets are transported by local swaps. For example, on the right half-chain place the two fast targets ahead of the two slow ones. In each step move the fast pair out two positions and the slow pair out one position, preserving internal order by adjacent exchanges. On the left move the other fast pair out two positions. This defines a common bounded-depth transport rule per step, with idle gates used if necessary. The observation time is the step count.

## Every one-site test agrees

Take any input operator $W$ and any one-site $V$ and compare normalized traces of $W_n V W_n V$ in the same time orientation as the transported input. For $V$ away from the control the normalized trace is a branch average. Distinct Pauli components of $W$ have zero cross trace at the input if the test is elsewhere. If the test is at the input, the common pair kills those cross terms. Equal components only see whether the tested site belongs to the set, with identical probabilities in both encoders. Signs on the transported $Y$ cancel. For a test at the control, cross-branch traces of nonidentity words vanish since the two sets differ on at least one target. The identity component and same-branch traces agree. This proves equality also for arbitrary linear combinations, and for the usual squared-commutator tests by the same argument. At infinite temperature every thermal contour reduces to normalized trace.

## The block thresholds differ

For blocks containing the control the marginal on reference and block is classical on the control. Its mutual information is the average of the two conditional mutual informations, since the control is independent of the reference. Within each branch all three nontrivial Bell terms vanish upon tracing out even one selected target. If all selected targets are present, the branch Clifford can be inverted on the block. Thus the conditional information is either zero or $2\log 2$. Smaller blocks have zero information whenever a larger one does, by monotonicity.

Between the two radii the information is $\log 2$ in A and zero in B. For each fixed $0<\epsilon<\log 2$ the threshold speeds are respectively one and two sites per step. The example tests exactly the missing inference from one-site statistics to simultaneous absence on the whole exterior. It does not rule out such an inference with additional dynamical hypotheses.

## Testing the variance condition

For a separate family of fixed-size comparisons, take $L,D$ of equal even cardinality $m$ with $m$ proportional to $n$, occupying sites between radii $3n/2$ and $2n$ on the two sides. Take a block just below those radii containing the key and $T$. The same branch calculation applies. These finite encoders can be implemented in depth $O(n)$ by moving the adjacent input and control registers along the line with swaps, applying the controlled gates while traversing each selected region, and undoing the transport after each sweep. A fixed unitary on three neighboring qubits costs bounded depth. This is a family indexed by system size.

In the tracial metric use all three nonidentity Pauli probes at every far site of $L,D$ in (9). The local sum of squared commutator operators has eigenvalue eight on a nonidentity one-qubit Pauli word and zero on the identity. Each nonidentity transported input Pauli has orthogonal components of equal squared norm $1/2$ in the two key sectors. In A their eigenvalues for the total count are $0,16m$. In B both eigenvalues are $8m$. The mean is $8m$ in both cases, while the variances are $64m^2$ and zero. The squared kernel projection is respectively $1/2$ and zero, attaining the projection part of (9). This tests the necessity of information beyond the first moment in this family.

## A family of tests using several sites away from the key

For a fixed $k$, use $k+1$ far pairs, all at radius $2n+O(k)$. Sample a uniform binary mask of even parity in A or odd parity in B, using $k$ mixed controls retained near the input. Select the pairs with bit one. In each case any $k$ of the bits have identical uniform joint law. A probe supported on at most $k$ far sites therefore gives identical four-point data in the two encoders, since in a Pauli expansion the untested sites contribute identity contractions and the input eliminates cross terms. Yet A retains $2^{-k}2\log 2$ between the radii and B retains zero. Use a fixed threshold strictly below the former value. This extension makes no claim about joint probes including the controls. For each fixed $k$ all initial gates have finite extent and the transport has depth bounded independently of $n$.
