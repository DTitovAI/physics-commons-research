# Rigidity and error floors for paired face-state decompositions

Denis Titov · Independent researcher

This note uses the **fixed-pair, termwise tensor-plane restriction** in proof.md. The ten-qubit number 15 and the twelve-qubit number 24 serve as starting points. The claims here concern equality cases, errors of approximation, and the effect of a change of target. No optimality statement here is about arbitrary stabilizers outside the tensor plane.

## Results

1. There are exactly 2430 unordered supports of 15 distinct stabilizer rays for the ten-qubit target in this class. Each has unique coefficients once ray representatives and target scale are fixed. There is one orbit under permutation of the five pairs and independent cyclic relabeling within each pair.
2. For the normalized target the distance in Hilbert norm from every linear combination with at most 14 terms is at least $\sqrt{3^{21}/2^{70}}$ for ten qubits. At twelve qubits the analogous bound for at most 23 terms is $\sqrt{3^{39}/2^{138}}$. The bounds apply to arbitrary complex coefficients, even if the approximant need not be normalized.
3. Take orthonormal logical axes $|0_L\rangle,|1_L\rangle$ along $F^{\otimes2},(F^\perp)^{\otimes2}$ respectively. Let
$$
 g=\sqrt{3^{23}/2^{75}},\qquad
 Y=\bigotimes_{j=1}^5(|0_L\rangle+\eta_j|1_L\rangle),\qquad
 h=(\textstyle\sum_j|\eta_j|^2)^{1/2}.
$$
For $0<h\le g/2$, **at least 16 terms** are required for $Y$. In fact its distance to the union of spans of at most 15 terms is at least $gh/2$. This isolates the minimum at the original product within this family of logical products. These perturbations stay in the same plane on each pair. They do not represent arbitrary rotations of each individual physical qubit.

## A. Equality census

In the coordinates of Section 3 of proof.md, put $z=-t$ and $s=(1,z,-z^2)$. The map sending the physical columns $(1-i)U_0,iU_1,U_2$ to $s_j(1,z^j)$ is a scaled isometry. The Gram matrices of the first two columns before and after the map are respectively $[[4,-2],[-2,4]]$ and $[[2,-1],[-1,2]]$. The target maps along the first coordinate and the orthogonal partner along the second. Thus in an orthonormal frame we may use the unnormalized column for each word $a$
$$
 v_a(x)=z^{a\cdot x},\qquad x\in\{0,1\}^n.
$$
The normalized target is the unit vector $e_0$ up to global phase. A cyclic shift is a diagonal unitary fixing $e_0$.

At equality on five sites the two slices on the last site have ten distinct prefixes each, with exactly five coincidences of equal coefficients and no other shared prefixes. The four-site census in proof.md supplies 153 symmetry representatives at size ten and 204363 total supports. Fix a representative for the lower slice and let the upper slice vary over all supports. The program rigidity.py enumerates all choices of five matching prefixes. It intersects integer bit sets indexed by the prefix and exact upper coefficient required by each choice. The common weights include the lower factor $t$. Every surviving pair has exactly those five shared entries. Append 2 for a shared prefix, 1 for lower only, 0 for upper only.

There are four surviving ordered pairs after the lower support is fixed in this way across the census. With base-three indices, most significant digit first and leading zeros included, one resulting support is

    1 5 17 30 77 93 116 118 123 159 184 207 218 232 235

Enumerating the $3^5 5!$ translations and permutations yields 2430 different supports, including all four representatives. Every image is feasible since these operations preserve the target ray. All minimal supports are independent, hence the coefficients are unique. An independent coordinatewise reversal is not used to identify these 2430 supports.

## B. Volume bound

Let $A$ be the $2^n$ by $r$ matrix of independent words spanning the chosen columns. Write $s(n,r)$ for the sum of the $r$ smallest Hamming weights of binary strings of length $n$, with multiplicities, including zero. Every $r$-row minor of $A$ is divisible in $\mathbb Z[z]$ by $(1-z)^{s(n,r)}$.

Indeed let rows be subsets and replace a row $S$ by
$$
 \sum_{J\subseteq S}(-1)^{|S|-|J|}A_{J,*}
   =\left(\prod_{j\in S}(z^{a_j}-1)\right)_a .
$$
This is an integral triangular operation with integral inverse. Each entry of row $S$ on the right is divisible by $(1-z)^{|S|}$. The inverse expresses the original minors as integral sums of transformed ones by determinant multilinearity. This proves the claim. Adjoining any number of coordinate columns retains the same divisibility on full-column minors by expansion in the added columns.

Let $E$ be a matrix of distinct unit coordinate columns such that $[A,E]$ has full column rank, and $P$ the orthogonal projector on the range of $A$. Then
$$
 \det(E^*(I-P)E)
 =\frac{\det([A,E]^*[A,E])}{\det(A^*A)}
 \ \ge\ G(n,r):=\frac{3^{s(n,r)}}{2^{nr}} .
$$
The equality is block elimination. At least one full-column minor is nonzero. The squared modulus of a nonzero Eisenstein integer is a positive integer, and $|1-z|^2=3$. The Gram determinant in the numerator is the sum of squared minor magnitudes. For the denominator, the squared column lengths are $2^n$, so Hadamard's inequality gives the stated bound. All eigenvalues on the left are at most one, and therefore even the smallest eigenvalue is at least $G(n,r)$.

For the second claim take $E=e_0$. Full rank follows from the exact minima. Eliminate redundant words first. The minima of $G(n,r)$ over the indicated ranges occur at the right endpoints, as checked by summing the binomial multiplicities in rigidity.py. In particular $s(5,14)=21$ and $s(6,23)=39$.

## C. Transverse directions

Let $A$ be the representative optimal support in A. Adjoin the five unit columns for rows of weight one as $E$. The resulting matrix has rank 20. A short integer certificate is elimination modulo seven after sending $z$ to 4, which satisfies $4^2+4+1=0$ modulo seven. A nonzero minor after reduction is a nonzero minor before reduction. All 2430 supports share this rank test because the operations relating them preserve the subspace of weight-one rows. By B with $s(5,15)=23$ we have
$$
 \|(I-P)E\eta\|\ge g\|\eta\| .
$$

Expand $Y=e_0+E\eta+R$. For $h\le1$, orthogonality of its coordinates gives
$$
 \|R\|^2=\prod_j(1+|\eta_j|^2)-1-h^2\le e^{h^2}-1-h^2\le h^4.
$$
The last inequality follows by the exponential series since $\sum_{k\ge2}1/k!<1$.

If $e_0$ lies in the candidate span, its support must be optimal, so the distance of $Y$ is at least $gh-h^2\ge gh/2$. If $e_0$ is outside the span, apply B with $E=e_0$ and $r\le15$ to obtain distance at least $g$ for $e_0$. For $Y$ the lower bound is $g-h-h^2\ge gh/2$ when $h\le g/2$ and $g<1/2$. These two cases cover all spans. For a normalized perturbed target divide the distance bound by $\|Y\|$.

## Reproduction and limitations

Run bounds.py before rigidity.py to check the base census and its five-site weight conclusions. The latter repeats the four-site enumeration and tests the equality orbit, transverse rank and determinant factors. Only the scalar upper bounds for the two original targets are covered by the supplied benchmark checker. The error floors are sufficient estimates. Their sharpness is not claimed.
