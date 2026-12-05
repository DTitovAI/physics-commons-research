# A limit on proofs that separate layers and vertical columns

Use the Hamiltonian and anchor coordinates of [Theorem 1](proof.md). By a column we mean the two-spin dimer at a fixed in-plane anchor in every layer. A layer contains all physical spins at a fixed height. Supports may include any subset of a layer or of a column.

**Theorem 2.** At interlayer coupling $h=9/100$ there is no identity expressing $H-E_D$ as a sum of positive semidefinite operators, each supported within a single layer or a single dimer column, valid on all sufficiently large even periodic boxes, if $g>c$. Here an exact rational $c$ lies between **0.611885758158** and **0.611885758159**. In particular such a proof cannot establish the target $g=0.63$. There is no bound on the size, sign pattern of Pauli coefficients, or translation period of those individual terms. This obstruction identifies a class of proof methods and leaves the physical ground-state energy undecided.

## Compatible single-dimer marginals

It suffices to exhibit positive normalized functionals on each plane and column, agreeing where their operator algebras overlap and giving the shifted Hamiltonian a negative expectation when combined. For a finite torus take a basis of the single-dimer operator space consisting of identity and traceless operators. A tensor word with at least two nonidentity dimer factors in one plane belongs to no column, and vice versa. Thus agreement on single-dimer densities defines a single linear functional on the sum of the plane and column operator spaces. It is positive on every proposed term. It need not extend to a positive state on the entire lattice.

Let a common single-dimer density be $(1-p)|s\rangle\langle s|+pI_t/3$, with $I_t$ identity on the triplet. Write $v<0$ for the unweighted planar unit-edge energy per dimer and $r=p/(-v)$. Choose a spin-one column trial with mean bond energy $e$. A mixture with probability $p$ of that trial on triplets and probability $1-p$ of a singlet column matches this marginal. The resulting functional gives the shifted energy per dimer
$$
                  p+gv+hpe=(-v)\big[r(1+he)-g\big].
$$
A strictly negative value rules out a sum of positive plane and column terms on that box.

## Horizontal planes

Tile each plane with $4\times24$ **physical-spin** rectangles, lower left corner $(0,1)$ modulo the two-spin periods in the reference layer. The [integer tensor file](planar-tile.json.gz) specifies a pure 96-spin vector by consecutive multiplication of its two real matrices per site, with scalar boundaries; sites are ordered across each width-four row. Independently average each tile density over global spin rotations. Internal scalar interactions keep their expectations and both one-spin expectations on a crossing bond vanish. The whole plane can be averaged over even translations and the lattice rotation $(x,y)\mapsto(-y,x+1)$ on square tori with sides multiples of 24. Even translations are transitive on anchors within each parity and the rotation interchanges their two parities. Shift the pattern by $(1,1)$ for odd layers. The resulting single-dimer densities have precisely the common form above.

Let $n$ be the squared norm and $d,w$ the unnormalized expectations of four times the internal intradimer and planar dot products over one tile. The $96/2$ dimers per tile include those cut by tile boundaries, with zero expectation on a cut exchange. Hence
$$
    r=\frac{2d+3\cdot96\,n}{-2w},\qquad
      0.699283512581<r<0.699283512582.
$$
The verifier reconstructs the bonds from physical coordinates and contracts integer matrices using arbitrary precision. For real states, $4S_i\cdot S_j=Z_i Z_j+2(S_i^+S_j^-+S_i^-S_j^+)$ has expectation $\langle Z_i Z_j\rangle+4\langle S_i^+S_j^-\rangle$. Norms contracted from the two ends agree. The variational search used to find the vector has no precision role in this proof. [Exact computation](verify_separation.py)

## Vertical columns

In the Cartesian spin-one basis the dot-product operator is $B=\mathbb P-|\Omega\rangle\langle\Omega|$, where $\Omega=|xx\rangle+|yy\rangle+|zz\rangle$. Use unit quaternions $\mathbf i,\mathbf j,\mathbf k$ as three site tensors. For an eight-site basis word take their ordered product. Apply the following three sets of invariant filters to the physical indices, with bonds numbered $0,\ldots,6$ from the left:

1. Apply $B$ on each even bond.
2. Apply $4I-B$ on each odd bond.
3. Apply $100I+tB$ on each even bond, with $t=13$ on bonds 0 and 6 and $t=2$ on 2 and 4.

Denote the resulting quaternion tensors by $A_s$, one for each eight-site word $s$. Put $R=\sum_s |A_s|^2$. For $m$ adjacent blocks use the density whose matrix entry for words $s,t$ is
$$
 R^{-m}\,\operatorname{Re}\!\left[
   (A_{s_1}\cdots A_{s_m})\,\overline{(A_{t_1}\cdots A_{t_m})}\right].
$$
This real Gram matrix is positive. Both sums $\sum_s\bar A_s A_s$ and $\sum_s A_s\bar A_s$ equal $R$, so it has trace one, and interior block marginals are independent of $m$. Quaternion conjugation by a unit quaternion rotates the Cartesian physical vector. Consequently the construction and all filters are spin-rotation covariant. Each single-site density is $I_t/3$.

For clarity, the one-block internal bond-sum expectation is $\sum_s A_s\cdot[(\sum_{i=0}^6 B_i)A]_s/R$, the dot denoting the four-component real inner product. To obtain the density for the two sites across a block boundary, define $L_{ca}=\sum_u\bar A_{uc}A_{ua}$ and $M_{bd}=\sum_v A_{bv}\bar A_{dv}$, where $u,v$ run over seven-site words. The entry in row $ab$, column $cd$ is $\operatorname{Re}(L_{ca}M_{bd})/R^2$. This gives the boundary bond expectation $e_b$ and the periodic mean $e_\infty=(E_{\rm internal}+e_b)/8$. Without filters both reduce to $-4/3$; the [integer computation](column_state.py) verifies that identity as a control. The filtered values are
$$
    e_\infty=-1.3886873389515\ldots,\qquad e_b=-1.2442066017472\ldots .
$$
Their exact rational values are recorded in [the certificate output](separation_verdict.json).

Tile a periodic column with independent copies of the $8m$-site density. Across a cut the bond expectation is zero, so the finite mean is $e_m=e_\infty-e_b/(8m)$. Taking $m=256$ already gives $r(1+he_m)<0.611923992917$, below 0.63. Letting $m$ increase yields $c=r(1+he_\infty)$ in the stated interval. For $g>c$ one can choose $m$ finite with $g>r(1+he_m)$, and arbitrarily large square even tori tiled in the three directions. This contradicts any proposed uniform decomposition of the specified class. A successful positive decomposition for the target must therefore include at least one term meeting more than one layer and more than one dimer column.

The spin-one variational method has a long history. The numerical comparison here concerns a restriction on the allowed supports in this three-dimensional proof problem. [Affleck, Kennedy, Lieb and Tasaki](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.59.799) · [Kim and coauthors](https://arxiv.org/abs/2005.10980)
