# Full-space certificate for the stacked orthogonal-dimer model

Denis Titov, independent researcher, 5 December 2026. Supplement to [Physics Commons #239](https://github.com/OpenRSI-Foundation/physics-commons/issues/239).

## Hamiltonian on the periodic lattice

Set the intradimer exchange to one and the interlayer exchange to $h=9/100$. The spins are on the vertices of the simple cubic grid. In layer $z$, the squares anchored at $x\equiv y\pmod 2$ carry a strong diagonal dimer. The diagonal rises if $x+z$ is even. Each horizontal unit edge has coupling $g$. Consecutive dimers with matching anchors in neighboring layers have exchange $h$ between each of their four endpoint pairs.

For a dimer $i$, write $T_i=S_{i,1}+S_{i,2}$ and $Q_i=S_{i,1}\cdot S_{i,2}+3/4$. Its singlet has $T_i=0$, and $Q_i$ is its triplet projector. The product of all singlets therefore has energy $E_D=-3N/8$ for $N$ spins. Each planar triangle interaction is $gT_i\cdot S_j$, where $j$ is a vertex opposite the strong diagonal. A vertical link contributes $hT_i\cdot T_j$.

## Finite certificate and its extension to arbitrary volumes

The certificate gives one local operator $K$. The arrays `points` and `extra` give its complete dimers and single spins. A dimer coordinate $(u,v,z)$ has anchor $(u+v,v-u,z)$. Each entry in `operators` specifies a scalar interaction, and the signed integers in `rational_certificate.numerators` specify all its coefficients over a common positive denominator. The stored decimal weights, when present, describe the numerical search. The verifier reads the rational coefficients.

The `conditional` terms are differences of two symmetry-related operators. Each consists of the triplet projector on a spectator dimer multiplied by a rotationally invariant interaction on two disjoint groups. These terms redistribute energy between overlapping fragments while leaving the lattice sum unchanged.

The exact Pauli expansion of $K$ is averaged over signed lattice-axis permutations that preserve the dimer covering, allowing in-plane interchange and vertical reversal. With even translations factored out, the group has 32 elements. Each transformed copy receives the factor $4/32$, with identical copies accumulated. The eight-site translation cell contains four dimers. The verifier checks equality to $H-E_D$ coefficient by coefficient, including the scalar term, in the infinite periodic algebra. It checks injectivity of each fragment in all even periodic boxes with sides at least four. In each direction every period greater than the coordinate span distinguishes every pair with different coordinates. It suffices to check the shorter even periods as well as a representative larger period. The coefficient identity descends to every such finite box. Positivity of $K$ then gives $H\succeq E_D$.

## Proof of local positivity

1. The local operator commutes with simultaneous spin rotations. Every irreducible representation of an even number of spin halves contains magnetization zero, and every irreducible representation of an odd number contains magnetization $+1/2$. Therefore its full lowest eigenvalue occurs in this central sector. Every primitive term annihilates the product of local dimer singlets tensored with any state of the single spins. The orthogonal complement is invariant.
2. On a complete dimer use the unnormalized columns $\lvert\uparrow\downarrow\rangle-\lvert\downarrow\uparrow\rangle$, $\lvert\uparrow\uparrow\rangle$, $\lvert\uparrow\downarrow\rangle+\lvert\downarrow\uparrow\rangle$, $\lvert\downarrow\downarrow\rangle$. A tensor product with $m$ length-$\sqrt{2}$ factors is divided by $2^{\lfloor m/2\rfloor}$. This rational change of basis is an invertible congruence on the retained sector. The code constructs the matrix independently from the Pauli words and clears all denominators. It checks integer symmetry exactly. For even cells of at least 20 spins the signed global spin flip commutes with the matrix. Its two integer bases consist of signed sums and differences on each two-element orbit and the appropriate fixed columns. The code checks the permutation, its sign and invariance before splitting.
3. The zero pattern splits the resulting integer matrix into connected blocks. For each block $M$, diagonal dominance with nonnegative diagonal suffices. Otherwise a numerical Cholesky calculation proposes an integer factor $B$. For a recorded nonnegative integer shift exponent $s$ we compute $R=2^s M-BB^{\mathsf T}$ and check $R_{ii}\geq\sum_{j\ne i}|R_{ij}|$ on every row. This proves $M\succeq0$. In the output $s=62-\mathtt{scale\_power}$. Positive margins certify through exact integer inequalities.
4. Floating-point dot products only multiply bounded integer limbs in this final test. The verifier checks that the sum of absolute terms of each such dot product is below $2^{53}$, so each operation is exact. It also bounds the signed residual and its row sums before interpreting fixed-width integer results. The finite-matrix reconstruction is checked entry by entry against an independently assembled ten-spin matrix including conditional interactions.

## A volume-independent gap

Write $g_*$ for the certified endpoint. All the final minimum row margins are strictly positive on the local complement of the singlet kernel. Let $a$ be their minimum after division by $2^{62-\mathtt{scale\_power}}$ for Gram blocks. A directly diagonally dominant block uses its unscaled margin. Let $\delta$ be the common positive integer matrix scaling and $p=2$ when the spin-flip sector split is used, $p=1$ otherwise. The columns of the dimer change of basis are orthogonal and have squared norms at most two. The columns of the optional parity basis are orthogonal and have squared norms at most two as well. Undoing both congruences gives $K\succeq\kappa(I-P_s)$, with $\kappa=a/(2p\delta)>0$ and $P_s$ the joint local singlet projector on the complete dimers. This argument extends from central magnetization to all representations because the projector also commutes with rotations.

For $f$ complete dimers in the fragment, $I-P_s\succeq f^{-1}\sum_{i\in F}Q_i$ follows by simultaneous diagonalization. The verifier counts exactly unit weight for each of the four dimer types per translation period after summing these local averages. Consequently

$$
H(g_*,h)-E_D \succeq \kappa\sum_i Q_i .
$$

Every vector orthogonal to the global product of singlets has at least one triplet in each component of its expansion, so the energy gap above this unique ground state is at least $\kappa$, uniformly in volume.

The lower endpoint $g=0$ has a direct proof. For each vertical link $T_i\cdot T_j\succeq-Q_i-Q_j$, by addition of two spin-one representations in the triplet sector. Every dimer belongs to two vertical links. Accordingly $H(0,h)-E_D\succeq(1-2h)\sum_iQ_i$. Since $H(g,h)$ is affine in $g$, the uniform gap throughout $0\le g\le g_*$ is at least $(1-g/g_*)(1-2h)+(g/g_*)\kappa$. The exact endpoint and comparison values are computed from the integer proof output by the gap verification program.

## Reproduction and context

The numerical value, rational data, command and verification logs are listed in the README. All volume and positivity checks in this proof use those public rational data. The Hilbert space includes arbitrarily large connected triplet components.

The existing community submission reports $g=25710339081/43152500600$ for minimum sides $6,6,4$ at the same interlayer coupling. The physical literature supplies context on cluster bounds and numerical three-dimensional phase diagrams. [Previous bound](https://github.com/OpenRSI-Foundation/physics-commons/issues/95#issuecomment-7395686942) · [Löw and Müller-Hartmann](https://arxiv.org/abs/cond-mat/0104385) · [Vlaar and Corboz](https://arxiv.org/abs/2302.07894)
