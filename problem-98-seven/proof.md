# A seven-dimer entanglement-depth requirement for the orthogonal-dimer stack

Denis Titov, independent researcher. AI-assisted mathematical follow-up to OpenPhysics Problem 98, 11 December 2026.

## Theorem

Fix the two dimensionless exchanges at the values in the problem, $g=J'/J=63/100$ and $h=J''/J=9/100$, with $J>0$. Each party in a horizontal layer is a whole strong dimer of two spin halves. A layer state is $k$-producible if it is a convex mixture of states that factor into groups of at most $k$ dimers. Groups can be disconnected and the partitions can vary across the mixture and between layers.

On any periodic box with even $L_x,L_y,L_z\ge8$, if every layer reduced state is six-producible, then

$$
\operatorname{Tr}(\rho H)-E_D\ \ge\ cJ\operatorname{Tr}(\rho D),\qquad
c=\begin{cases}7/10000&L_z=8,\\151/100000&L_z\ge10.\end{cases}
$$

Here $E_D=-3NJ/8$ for $N$ physical spins, and $D$ counts dimers in the triplet subspace. The three-dimensional state may have arbitrary interlayer correlations. Any state different from the dimer singlet product that attains energy at most $E_D$ therefore needs entanglement depth at least **seven dimers in at least one layer**. For even planar periods at least six and the same range of heights, the same energy inequality holds for five-producible layers, giving a depth requirement of **six**. The unrestricted ground-state question at the target remains open. [Problem and geometry](https://openrsi.foundation/openrsi-physics/#task-frontier-ortho-dimer-3d)

## An observable in a single layer

Write $(H-E_D)/J=D+gB+hV$. For each dimer $i$, let $T_i=S_{i,1}+S_{i,2}$ and $Q_i=T_i^2/2$. Then $D=\sum_iQ_i$. Each of the two planar outgoing triangles at $i$ contributes $T_i\cdot S_t$ to $B$, where $S_t$ is one spin of its neighbouring target dimer. The two incoming triangles at a target use different tips. Vertical bonds contribute $T_{i,z}\cdot T_{i,z+1}$ to $V$. Define $a=1743/2000$ and $W_z=aD_z+gB_z$, using the triplet count and the exchanges in layer $z$. We prove $\langle W_z\rangle\ge0$ on every layer state in the claimed class. [Earlier finite-volume formulation](https://github.com/OpenRSI-Foundation/physics-commons/issues/239)

Take a product component of a layer mixture and one connected part $C$ of a group in its partition. Count a term in this part if its source dimer lies in $C$. Every outgoing arrow whose target is outside $C$ points to a different partition group, because a neighbouring member of the same group would belong to the same connected part. Its energy therefore factors into $\langle T_i\rangle\cdot\langle S_t\rangle$. Each tip has $|\langle S_t\rangle|\le1/2$. For a source with $d_i$ internal outgoing arrows put $m_i=2-d_i$. For a reduced state on $C$ the total external contribution is bounded below by $-g\sum_i m_i|\langle T_i\rangle|/2$.

Let $B_C$ sum the internal arrows. It suffices to certify, for independent unit vectors $n_i$ on the boundary sources,

$$
a\sum_{i\in C}Q_i+gB_C-\frac g2\sum_i m_i n_i\cdot T_i\ \succeq\ 0. \tag{1}
$$

The field directions can then be chosen along the mean source spins, with any choice for a zero mean. A sum over connected parts followed by convexity proves the layer claim. This permits all correlations within $C$ and arbitrary correlations among exterior tips in their own groups.

## Sources with at most one internal outgoing arrow

If $d_i=0$, the two external means together have length at most one and $|\langle T_i\rangle|\le\langle Q_i\rangle$. The required onsite coefficient is at most $g$.

For $d_i=1$ the other tip can supply a field of length at most $1/2$. Use a rotation to align it with the $z$-axis. On a triplet source the operator $T\cdot S- T^z/2$ has smallest eigenvalue $-(1+\sqrt3)/2$. In total magnetization $1/2$ the two-dimensional block has diagonal $(-1,0)$ and off-diagonal $1/\sqrt2$. The other doublet has eigenvalues $\pm1/\sqrt2$ and the two extreme sectors have energies 0 and 1. A source singlet gives zero. A field of smaller length is a convex combination of the two opposite maximal fields. The exact comparison $g(1+\sqrt3)/2<a$ proves the bound per source. A separate construction from three physical spins checks the spectrum. [Spin check](crosscheck.py)

This argument works at arbitrary group size if each source has at most one internal outgoing arrow.

## Isotropic allocations for six-dimer groups

For every remaining directed type, the supplied rational table gives one rotation-invariant operator $K_f$ for each source $f$ with $m_f>0$. The ordered list of basis operators for each row consists of all onsite $Q_i$, all internal arrows $T_i\cdot S_{j,t}$ and the products $Q_iQ_j$ on these arrows. The verifier checks the exact column sums,

$$
\sum_f K_f=a\sum_i Q_i+g B_C.
$$

In particular the coefficients of every extra $Q_iQ_j$ sum to zero. For each row separately it proves

$$
K_f-\frac{g m_f}{2}T_f^z\ \succeq\ 0. \tag{2}
$$

A simultaneous spin rotation on $C$ preserves $K_f$ and sends $T_f^z$ to $n_f\cdot T_f$ for any chosen unit vector. Each row is a valid operator inequality in its own direction. The sum of these inequalities proves (1), even when all the directions differ. This step permits a certificate for the six-dimer rectangle where the earlier sign-reversed auxiliary matrix had a negative test vector. A negative direction of that auxiliary matrix alone has no implication for the physical ground-state energy.

The rational weights have denominator $10^7$. To obtain candidate weights we optimized the smallest eigenvalues subject to the prescribed column sums and added linear constraints from trial vectors. Rounding preserved the column sums exactly. The proof uses the resulting integer checks. [Rational weights](weights.json) · [Verifier](verify.py)

### Enumeration and arithmetic

With centre coordinates $u=(x-y)/2$, $v=(x+y)/2$, the dimer adjacency graph is a square lattice. Sources with $u+v+z$ even point in both $u$ directions, the others in both $v$ directions. The verifier grows every fixed polyomino and tries both parities. For sizes one to six the fixed shape counts are $1,2,6,19,63,216$. Relabelling the directed graphs gives $1,1,3,7,19,53$ types. At a target an exchange of the two constituent spins identifies the two possible assignments of a single internal tip, or interchanges a pair of tips together with the incoming arrows.

A nonzero physical winding $(pL_x,qL_y)$ has Manhattan length $\max(|pL_x|,|qL_y|)$ in centre coordinates. A connected set on at most $k$ dimers lifts to the infinite graph if both planar periods exceed $k$. Lift a spanning tree. Any conflicting extra edge would make a noncontractible walk of length at most $k$. This proves the respective period cutoffs in the theorem. An independent enumeration from the physical spin bonds finds four additional six-site graph types on a $6\times6$ torus and three on a $6\times8$ torus. The seven-dimer claim is confined to planar periods of at least eight. [Geometry checks](crosscheck.json)

Of the 84 planar types, 24 admit the analytic source bound above. For the other 60 types, (2) preserves the number of up spins. The verifier checks every magnetization sector on the $2k$ spins, with largest block order 924. It uses $4S_a\cdot S_b=2\,\mathrm{Swap}_{a,b}-I$ and $2Q_i=I+\mathrm{Swap}_{i,1;i,2}$. The physical matrix scaled by $4\times10^7$ has integer entries. The all-singlet vector is annihilated exactly. Adding its orthogonal projector removes that kernel during verification and leaves the sign on its orthogonal complement intact. A proposed Cholesky factor is rounded to integers. Exact row bounds certify positivity of the remaining Gram residual. The 3,284 planar block checks cover 885,120 sector dimensions with multiplicity. [Verification record](checks.json) · [Pinned Gram routine](https://github.com/DTitovAI/physics-commons-research/blob/8b958ea55f6334f4fa4e08bc39754e66348a4ae1/problem-98-mixed/verify_mixed.py)

### Larger correlated groups

Within any partition group, follow all internal outgoing arrows starting at vertices with two internal outgoing arrows. Denote the reachable set, including those starting vertices, by $R$. A source outside $R$ has at most one internal outgoing arrow, so its entire energy contribution obeys the single-source inequality even if its internal tip belongs to $R$. An arrow from $R$ to the same group stays in $R$ by construction. Hence the same theorem also applies to groups of arbitrary size whenever every connected component of $R$ has at most six vertices (five for the smaller planar periods). This permits arbitrarily long incoming paths. The argument concerns the states of whole layers and does not identify an entangled reduced state on seven specified dimers.

## Interlayer energy and symmetry

The interlayer exchange has a state-independent bound $V\succeq-vD$. The rational values used here are $v=71/50$ for height at least eight and $v=1411/1000$ for height at least ten. To verify them on one column, weight successive bonds of an open window by $(1,2,3,3,2,1)$ or $(1,3,5,6,6,5,3,1)$. Give each site half the sum of its two incident weights, taking the missing outside weight as zero. Each bond preserves both triplet projections. In an occupation sector the operator breaks up into consecutive runs of spin-one sites. The zero-magnetization subspace contains each spin multiplet. A staggered rotation around $z$ makes the off-diagonal entries nonpositive. For every nonempty run, the verifier exhibits a positive integer vector $w$ for the scaled matrix $M$ and checks $Mw>0$. The congruence by $\operatorname{diag}(w)$ is then strictly diagonally dominant. The 28 and 45 run checks cover every location in the two windows. Translating the windows gives the claimed column inequality since total site and bond weights agree. It holds for arbitrary states of the stack. [Vertical verification](vertical.py)

Write $D=\sum_z D_z$. The planar bounds and the vertical estimate give

$$
(\langle H\rangle-E_D)/J\ \ge\sum_z\langle W_z\rangle+(1-a-hv)\langle D\rangle.
$$

The coefficient $1-a-hv$ gives the two positive constants in the theorem. The commuting triplet projectors imply $D\succeq I-|D_0\rangle\langle D_0|$ for the singlet product $|D_0\rangle$. Thus a different state at or below $E_D$ has $\langle D\rangle>0$ and $\sum_z\langle W_z\rangle<0$. In particular the sign of at least one layer observable certifies the required depth. For a state invariant under $(x,y,z)\mapsto(x+1,y+1,z+1)$ every layer has the same expectation. Every layer then has a negative witness. Averaging any competitor over this symmetry preserves its energy and total triplet count.

A quantitative consequence uses the earlier isolated-layer inequality $D_z+gB_z\succeq(41/5000)D_z$. Put $S=\{z:\langle W_z\rangle<0\}$. For each layer, $W_z\succeq-(1203/10000)D_z$. In a competing state, the layers in $S$ therefore carry at least $7/1203$ of the expected total triplet count at height eight, and $151/12030$ at heights at least ten. These fractions concern triplet weight. [Earlier planar certificate and instructions](https://github.com/DTitovAI/physics-commons-research/blob/77b7afef2d12c4398e8c4be0f306b9de0c9502eb/problem-98-overlap/README.md)

## Scope and sources

The unrestricted estimate through $g=0.615758$ at $h=0.09$ and the earlier exact result on wrapped $4\times4$ layers concern different hypotheses. The earlier theorem limiting the size of connected occupied triplet components is a condition on occupation patterns. The present criterion concerns factorization and convex mixtures, allows the entire layer to be occupied, and supplies a layer observable. We make no general claim of priority for the energy-witness method. The earlier plane/column separation theorem already supplies a stronger obstruction than the auxiliary scalar estimate considered during the first private iteration. [Earlier certificate by another contributor](https://github.com/OpenRSI-Foundation/physics-commons/issues/95) · [Occupation and separation theorems](https://github.com/OpenRSI-Foundation/physics-commons/issues/239) · [Wrapped tube](https://github.com/OpenRSI-Foundation/physics-commons/issues/257) · [Unrestricted bound](https://github.com/OpenRSI-Foundation/physics-commons/issues/277) · [Gühne and Tóth on energy witnesses](https://arxiv.org/abs/quant-ph/0510186)
