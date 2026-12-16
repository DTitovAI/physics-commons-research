# Two open regimes for a planar cut

Use coordinates $x,y=0,\dots,L$ and forward shifts $S_x,S_y$ sending each site ket to its successor, with the ket sent to zero when the successor is absent. For square samples, cones and larger faces the same notation always means the relevant cut.

## 1. Robust absence despite a protected singular signal

Take two orbitals $A,B$ and
$$
 H(c)=c I+\begin{pmatrix}S_x&-16 S_y^*\\16 S_y&S_x^*\end{pmatrix},
 \qquad c=3/4 .
$$
Every $A$ row at $y$ pairs with the $B$ row at $y+1$ when present. On these pairs the off-diagonal piece has least singular value 16, the horizontal part norm at most 1. All paired blocks have a two-sided gap at zero by the Neumann series, also on half-lines and corners. The only leftovers in a finite square are $A$ at the top and $B$ at the bottom. They carry $c+S_x$ and $c+S_x^*$ respectively.

On the bulk and all edges, for $|\lambda|\le1/8$, the only possible leftovers are **bilateral** shifts plus $c-\lambda$, with inverse norm at most 8. On the vertices the unpaired row is unilateral. A forward unilateral shift $S$ plus $c-\lambda$ is bounded below by $1-|c-\lambda|$ and has index $-1$, by deformation from $S$. Its reversed counterpart has index $+1$. Thus in order bottom left, bottom right, top left, top right the indices are $(+1,-1,-1,+1)$. At zero there are exactly two collapsing singular values by [Theorem 2](singular.md). Directly the finite shift blocks have geometric approximate null vectors with residual at most $c^{L+1}$, by truncating the half-line kernel. The **finite** leftover eigenvalues all equal $c$.

### An open set, including nonseparable couplings

In fact every finite spectrum misses the closed disk $|\lambda|\le1/8$ even after a sufficiently small perturbation of any given fixed range. For $L\ge1$ let the positive diagonal $W$ have entries
$$
             W(x,y)=2^{x(1-2y/L)}
$$
on both orbitals, and examine $W(H(c)-\lambda)W^{-1}$. On the bottom row the backward horizontal shift has norm $1/2$ and on the top row the forward shift has norm $1/2$. The two unpaired blocks are bounded below by $3/4-1/8-1/2=1/8$. On a paired block both vertical factors are between $1/4$ and $4$, making the off-diagonal part bounded below by 4. The horizontal norm is at most 2, so the paired gap is at least $4-2-3/4-1/8>1/8$.

For a perturbation $E$ of sup range $R$ the weight ratio along any allowed hopping is at most $2^{3R}$ by moving one coordinate at a time. Every site block has norm at most $\|E\|$, so the row and column sum bound gives
$$
 \|W E W^{-1}\|\le (2R+1)^2\,2^{3R}\|E\|.
$$
Consequently $(2R+1)^2\,2^{3R}\|E\|<1/8$ suffices, uniformly in $L$. For a translation-invariant perturbation obeying this bound on the full lattice, all compressed norms are at most the same unweighted norm. All nonvertex gaps persist and the corner indices stay fixed. This includes general short-range mixing of orbitals, not required to respect the original row decomposition. For nonuniform finite perturbations the eigenvalue exclusion still holds. No index claim for a new disordered bulk is needed.

The weights are badly conditioned as $L$ grows. Unrestricted perturbations with arbitrarily small norm can put an eigenvalue at zero by the singular-vector test. This explains why the full stability radius in [Theorem 1](cones.md) is different. Along the path $0\le c\le3/4$ the nonvertex gaps and corner indices in the disk persist, yet at $c=0$ the open spectrum has $2(L+1)$ exact zeros counted algebraically. Thus a count of all open eigenvalues in the disk cannot be homotopy invariant under these point gaps alone. This last count is not protected.

## 2. Stable eigenvalue island under arbitrary small nonnormal perturbations

For four orbitals take
$$
 D_x=\begin{pmatrix}0&S_x^*\\S_x&0\end{pmatrix},\qquad
 H_0=\begin{pmatrix}D_x&4S_y^* I_2\\4S_y I_2&-D_x\end{pmatrix}.
$$
The vertical pairs square to $D_x^2+16I$ on either row. Every unpaired row carries $\pm D_x$, a set of unit dimers plus exactly one dangling site at each open end of the row. Thus the bulk and every nonvertex model avoid $|z|\le1/2$. Each vertex cone has one zero within this circle, and no other spectrum there. Every finite square has four such modes. Since the starting matrices are self-adjoint with contour gap $1/2$, every common bulk perturbation of norm strictly below $1/2$ preserves all these counts by a resolvent series. In particular the four-mode conclusion holds for generic complex perturbations of fixed finite range in this ball, with no exact symmetry imposed. For the convergence statement use Theorem 1. Arbitrary small dense perturbations of the finite matrices preserve the count as well, but need not preserve localization.

For illustration [check.py](check.py) directly constructs both open matrices. [stress.py](stress.py) also tests the weighted bound after couplings breaking the row decomposition and compares vertex walk counts to diagonalization on a triangular cut. These checks are finite sanity tests.

## 3. A nonrectangular check

Take $x,y\ge0,\ x+y\le L$. With three orbitals join all pairs in the triples
$$
       A_{x,y},\quad B_{x-1,y},\quad C_{x,y-1}
$$
of the full plane by reciprocal unit hoppings, then compress. The triples partition the orbitals. Complete triples have spectrum $2,-1,-1$ and two survivors give a unit dimer. The only singles come from anchors $(0,0),(L+1,0),(0,L+1)$, one at each vertex. In the three half-spaces no singles occur. The contour $|z|=1/2$ therefore detects one mode at each vertex, stable for bulk perturbations of norm below $1/2$. The walk check uses a nonunitary on-site similarity as well. This gives an example where the set of vertex models is not a product of signs.
