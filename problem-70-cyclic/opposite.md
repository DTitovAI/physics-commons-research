# A separable two-qutrit state missed by a fixed three-pair test

Consider splitting an operator into three positive PPT matrices, one on each coordinate pair of rows of the first factor. Their off-diagonal blocks are prescribed, but the diagonal blocks can be shared by arbitrary Hermitian matrices. Such a split suffices by the [two-by-three theorem](https://arxiv.org/abs/quant-ph/9605038).

Here is an exact obstruction to fixing the basis in advance. Use coordinates modulo three. Let
$$
  f_k=(|i,j\rangle+|j,i\rangle)/\sqrt2,\qquad
  \{i,j,k\}=\{0,1,2\}.
$$
Let $P$ project onto the two-plane of combinations of the $f_k$ whose coefficients sum to zero. Write $v_i=7e_i-\mathbf 1$. Define a Hermitian matrix $H$ by its three-by-three blocks
$$
  H_{ii}=v_i v_i^*,\qquad H_{ij}=-v_j v_i^*\quad(i\ne j).
$$
Each two-row compression of $H$ is the partial transpose on the first side of the projector (without normalization) onto $|i\rangle v_i-|j\rangle v_j$. Thus every split of the indicated kind has nonnegative trace against $H$, regardless of the sharing rule. In the $f$ basis the compression of $H$ has diagonal $1-36=-35$ and off-diagonal $6$. Indeed the four off-diagonal contributions before division by two are $6,-1,1,6$ up to order. Consequently
$$
  \operatorname{Tr} H=114,\quad \operatorname{Tr} HP=-82,\qquad
  \operatorname{Tr}H(P+bI)<0\quad\text{if } b<41/57.
$$
This includes $b=1/\sqrt{2}$ because $2\cdot41^2>57^2$. That value is the exact absolute-PPT threshold for rank two. The two smallest eigenvalues of a partially transposed unit pure projector sum to $-s_1(s_2+s_3)$ for ordered Schmidt coefficients. Their magnitude is at most $1/\sqrt{2}$, with equality at $(1/\sqrt2,1/2,1/2)$. Pair the two-plane with those two eigenvectors.

The [integer checks](check_pair.py) include a test on a product vector.

## Direct check of separability

Apply the same discrete Fourier transform on both factors. The two Fourier modes of the coefficients now have disjoint supports. Up to signs and ordering the normalized spanning vectors become
$$
 (|01\rangle+|10\rangle-2|22\rangle)/\sqrt6,\qquad
 (|02\rangle+|20\rangle-2|11\rangle)/\sqrt6.
$$
For example the original mode has matrix entries proportional to $z_i+z_j-2\delta_{ij}z_i$, where $z_i=\exp(2\pi \mathrm i i/3)$ or its conjugate. Transform the two linear terms and the diagonal term separately to get the coefficients $3-2,3-2,-2$.

For a vector $\psi=\sum_i c_i |i,\pi(i)\rangle$, use independent fourth roots $u_i$. Average the projector on the product of the two vectors with coefficients $\sqrt{|c_i|}u_i$ on $i$ and $\operatorname{sgn}(c_i)\sqrt{|c_i|}\bar u_i$ on $\pi(i)$, for these real coefficients. The average is $\psi\psi^*$ plus diagonal entries $|c_i c_j|$ on $(i,\pi(j))$ for $i\ne j$. Each extra entry is at most $1/3$. For two vectors, $b=2/3$ pays every entry, with a nonnegative diagonal remainder. Thus $P+bI$ is separable even throughout $[2/3,41/57)$, where no coordinate two-row PPT split exists in the original basis.

The obstruction is a limitation of the test. In particular $H$ itself has negative expectation on $\mathbf 1\otimes\mathbf 1$, so it is not a block-positive entanglement witness.
