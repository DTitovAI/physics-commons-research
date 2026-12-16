# A 19-term commutator identity with two free field elements

In any field choose distinct $u,v$ outside $\{0,1\}$. Such a choice exists for all fields of size at least four. For all $3\times3$ matrices $X,Y$ the following formula holds with the nineteen rows of [terms.txt](terms.txt).

$$XY-YX=\sum_{r=1}^{19} w_r\,\operatorname{tr}(A_r X)\operatorname{tr}(B_r Y)\,C_r.$$

Each line has four fields separated by vertical bars, in the order $w,A,B,C$. Matrices are in row order. A dot is zero. Juxtaposition is multiplication, with a slash dividing the entire product on its left by the product on its right. For example `-ub/va` means $-ub/(va)$. Set

$$a=1-u,\qquad b=1-v,\qquad c=v-u,\qquad f=2-u,\qquad g=(2v-u)/v.$$

**Finite polynomial proof.** Set $D=uvab^2c$. For each $i,j,k,l,m,n\in\{1,2,3\}$ check the coefficient of $X_{ij}Y_{kl}$ in entry $(m,n)$. Form

$$
\sum_r D\,w_r (A_r)_{ji}(B_r)_{lk}(C_r)_{mn}
-D(\delta_{jk}\delta_{im}\delta_{ln}-\delta_{li}\delta_{km}\delta_{jn}).
$$

The `prove` routine in [split.py](split.py) rewrites each nonzero product in powers of $u,v,a,b,c,f,2v-u$. It checks that the exponents after multiplication by $D$ are nonnegative, then expands in $\mathbb Z[u,v]$ by convolution of integer coefficient dictionaries. In each of 729 cases the reduced dictionary is empty. Since $D$ is a unit at the allowed specializations, reduction to any characteristic gives the identity.

For the official rational instance take $u=1/2,\ v=2/3$. Restrict to the traceless basis with off-diagonal matrix units in row order and then $E_{11}-E_{22}, E_{22}-E_{33}$. The two input functionals use transposed off-diagonal entries and adjacent diagonal differences. The output coordinates are the ordinary off-diagonal entries followed by $C_{11},-C_{33}$, with the scalar $w$ absorbed. The script checks the trace of every specialized $C$ and writes [decomp.json](submission/decomp.json). The general commutator formula itself is an identity of full matrices, so its validity does not depend on trace duality being nondegenerate on the traceless subspace.

This gives an upper bound. We make no minimality or orbit-dimension claim for the commutator formula. The proof of independent invariants in [proof.md](proof.md) concerns octonions only.
