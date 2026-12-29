# Replay of the only fixed-face input to Theorem 2

The claim is the one in [the December 18 derivation, §2](../../face/boundary.md). In two qutrits let $e=\mathrm{vec}(I_3)/\sqrt3$, $K=I-ee^*$. Then $K+L$ is separable for Hermitian $L=KLK$ with $\|L\|_F\le7/20$.

For a uniform unit vector $x\in\mathbb C^3$ write $Q=I-xx^*$. Use $D=Q\otimes\bar Q-|\mathrm{vec}(Q)\rangle\langle\mathrm{vec}(Q)|/2$, $C=xx^*\otimes\bar Q$ and $J=D+C$. Interchange the two factors with probability $1/2$. The orthogonal projections $D,C$ sum to a projection annihilating $e$ and supported on a three-by-two system (or its swap). The seed $2D+C$ dominates $J$. On that small system its partial transpose is bounded below by the identity on the transposed slice, by choosing a basis taking $x$ to the third coordinate. On the two-by-two part the partial transpose is twice identity minus swap and on the rest it is identity. The seed has trace eight, is supported on $K$, and its expectation is $K$ by conjugation invariance. The conjugation representation on traceless matrices is irreducible. Diagonal phases and permutations extract every off-diagonal unit from any one, and plane rotations produce diagonal differences and convert a nonzero traceless diagonal to a matrix with an off-diagonal entry.

The frame map $\mathcal S(H)=\mathbb E[JHJ]$ is self-adjoint. In [the separate polynomial verification](../frame.py) its rational matrix is computed on all 81 indexed entries using
$$
 \mathbb E x^\alpha\bar x^\beta =
 \mathbf1_{\alpha=\beta}\frac{2\prod_i\alpha_i!}{(2+\sum_i\alpha_i)!}
$$
from uniform complex phases and uniform squared lengths on the simplex. The code uses the projection onto the 64-dimensional space $H=KHK$, verifies that it contains the range, then proves the polynomial with roots $7/20,133/360,17/40,1/2,5/8$ vanishes on that space, in exact integer arithmetic. No zero eigenvalue is possible there. The first five trace moments give respective multiplicities $20,27,8,8,1$ by invertibility of the Vandermonde system. This avoids dependence on the previous symbolic eigensolver.

Thus on this space the Hermitian preimage $H=\mathcal S^{-1}(L)$ satisfies $\|H\|_F\le1$. The seed plus $JHJ$ is positive on $J$, vanishes outside $J$, and stays PPT since the Frobenius norm bounds the operator norm even after partial transpose. It remains supported in a three-by-two local system, where the [PPT criterion is sufficient](https://arxiv.org/abs/quant-ph/9605038). Averaging proves the claim, including equality. This argument supplies a face ball only for this particular rank-eight projection.
