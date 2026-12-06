# Occupied perpendicular face pairs and their quantum coherence in the orthogonal-dimer stack

Denis Titov, independent researcher. AI-assisted partial results for [Physics Commons Problem 98](https://openrsi.foundation/openrsi-physics/#task-frontier-ortho-dimer-3d), 6 December 2026.

We work at **both prescribed exchanges simultaneously**, $g=63/100$ and $h=9/100$, on every periodic box with even physical periods of at least four. A pair consists of a planar square of dimer centres and a vertical square sharing one edge. Its six distinct dimers must all be triplets to count as occupied. Let $M$ count such occupied pairs with their lattice multiplicities, and $D$ count triplet dimers.

* Every state of energy below the dimer product must have $\langle M\rangle>(54/15625)\langle D\rangle$. This forces the two kinds of squares to occur **together on a common edge** at any mean triplet count.
* Even with arbitrarily many such pairs, **every state block diagonal in the total $M$** has energy at least $E_D+(9J/25000)\langle D\rangle$. No restrictions are placed on the locations of the pairs within a fixed count. The conclusion also holds whenever the state's matrix elements between counts differing by 1 through 48 vanish.
* A lower-energy state needs [quantified local singlet–triplet coherence](fluctuations.md). A hypothetical gapped competing ground space must have extensive fluctuations of $M$ if its mean triplet count is extensive. The latter statement uses the normalized ground-space projection specified there.

These are restrictions on competitors for the original Hamiltonian. They leave the unrestricted target open. The previous [general bound through $g=0.615710$ at $h=0.09$](../problem-98-bridges/README.md) is unchanged.

## Hamiltonian and counting convention

For $N$ physical spins of magnitude $1/2$ and intradimer exchange $J>0$, the dimer product has energy $E_D=-3NJ/8$. Put $T_i=\mathbf S_{i,1}+\mathbf S_{i,2}$, $Q_i=\mathbf S_{i,1}\cdot\mathbf S_{i,2}+3/4$, and $D=\sum_i Q_i$. The $Q_i$ are commuting orthogonal projectors. Use the [physical lattice and directed triangles](../problem-98-mixed/proof.md) of the stacked model. The shifted operator in strong-bond units is
$$
K=(H-E_D)/J=D+g\sum_{i\to j}T_i\cdot\mathbf S_{j,\alpha(i,j)}
 + h\sum_{\langle i,j\rangle_z}T_i\cdot T_j .
$$
Each planar source has two outgoing triangles and each target receives one at each of its two spins. The vertical sum uses each aligned consecutive pair once.

Plaquettes with a dimer have lower-left coordinates $(x,y,z)$ with $x\equiv y\bmod 2$. The diagonal rises for $x+z$ even and falls otherwise. Dimer-centre coordinates are $(u,v,z)=((x-y)/2,(x+y)/2,z)$ with periods induced from the physical box. From each unit planar square choose any one of its four edges and either adjacent layer. Add the copies of the two edge endpoints in that layer. Write $\mathcal F$ for this set of labeled choices, $F_s=\prod_{i\in s}Q_i$ and $M=\sum_{s\in\mathcal F}F_s$. There are eight choices per planar square. Every dimer occurs in 48 choices by translation of the six positions in each of eight shapes. Labels are counted even in periodic quotients. The six sites within a choice remain distinct.

The [earlier argument](../problem-98-bridges/switch.md) forced simultaneous planar and vertical squares for a mean of at least 510 triplets, allowing arbitrary distance. For example, take both planar periods divisible by four and at least six layers. Occupy layer zero completely, and just the even-$u$ rows in layers two and three. Leave all other dimers singlets. For $n$ dimers per layer this gives $2n$ triplets, $n$ planar squares and $n/2$ vertical squares, yet $M=0$. The new exclusions also apply to coherent superpositions obtained by removing any of those triplets. This example illustrates the geometric difference alone.

## First operator inequality

The [incidence certificate](edge/bulk.json) gives
$$
K+\frac{5}{32}M\succeq\frac{27}{50000}D.
\tag{1}
$$
In the local operator the coefficient of the marked projector is $5/4$. The ordered list of nine dimer positions is
$$
(0,-1,1),(0,-1,0),(0,0,0),(0,0,1),(1,0,1),(1,0,0),(0,1,0),(2,0,0),(1,1,0).
$$
The zero-based indices $2,3,4,5,6,8$ give mask 380. Positions $2,5,6,8$ form the planar face and $2,3,4,5$ the vertical one. The local diagonal also subtracts $3/50000$ per occupied dimer. Summing the physical symmetry images with even translations gives $D$ for each single position and $M/8$ for the marked product. The verification below checks these multiplicities. Dividing the two coefficients in (1) gives the first necessary condition.

## Second operator inequality

For a projector $F$ let
$$
\mathcal P^F_r(A)=FAF+(I-F)A(I-F)+r\big[FA(I-F)+(I-F)AF\big].
$$
For $-1\le r\le1$ this is a mixture of conjugations by $I$ and $I-2F$ with probabilities $(1+r)/2$ and $(1-r)/2$. It preserves positivity. All maps for our commuting projectors commute. Define
$$
K_{1/2}=\left(\prod_{s\in\mathcal F}\mathcal P^{F_s}_{1/2}\right)(K).
$$
The [coherence certificate](coherence/bulk.json) proves
$$
K_{1/2}\succeq\frac{9}{25000}D.
\tag{2}
$$

Here the local test subtracts $1/25000$ per occupied dimer, uses **zero** incidence penalty, and applies just one map to the 20-spin term, for its own marked six dimers. To prove (2), denote the translated terms before this map by $A_l$, absorbing their positive weights. Their sum is $K-(9/25000)D$. For each $l$, the local test proves $\mathcal P_{1/2}^{F_{s(l)}}(A_l)\succeq0$. Apply the maps for all other labels to this positive operator. Each resulting summand is the image of $A_l$ under the *same full product* of maps. Sum and use that $D$ is fixed. This order of operations allows orbit differences in the undamped operators to cancel even when they would not cancel after separate, different local maps.

In the joint occupation basis the full map multiplies a block by $2^{-k}$ if exactly $k$ of the labeled indicators differ. In the physical $K$, every off-diagonal block between distinct occupation patterns changes a **single** dimer. This follows from the triangle decomposition, since each $T_i$ preserves its dimer spin. Adding one triplet can only create occurrences, and removing one can only destroy them. Therefore $k$ is exactly the absolute difference of the two total counts, between zero and 48. For $P_m=\mathbf1_{M=m}$,
$$
K_{1/2}=\sum_{m,n}2^{-|m-n|}P_m K P_n .
$$
This last formula uses the physical single-flip rule. It is not asserted for arbitrary 20-spin terms. In particular $P_m K P_m\succeq (9/25000)P_m D P_m$. A density matrix without coherence between the indicated different counts has identical expectations of $K$ and $K_{1/2}$. The fixed-count spaces need not be invariant. The only vector annihilated by $D$ is the dimer product.

[Local trace-norm bound, singlet positions and a variance–gap inequality](fluctuations.md) · [What prevents direct removal of the attenuation](limit.md)

## Verifying the local inequalities

1. [The replay](replay.py) freezes the saved numerical proposals into rational exchange coefficients, then checks the resulting files byte for byte. Only the rational operators enter the proof. The [physical identity](../problem-98-correlations/verify.py) expands all parent terms, including symmetrized products, in Pauli words. The 32 symmetry images have weight $4/32$ each, since an even translation cell has four dimers. On summing, each parent gives exactly $K$. Additional rows in the coefficient tables add differences of symmetry-equivalent observables with the same translated sum. [The orbit check](../problem-98-overlap/overlap_verify.py) checks every row and disjointness of all spectators.
2. The marked six sites are compared to all four anchor parity classes and eight face choices, exactly once per class and choice. The class of an anchor modulo even physical translations is $(u+v\bmod2,z\bmod2)$. The periodic support check tests every short even period at which any sites could coincide. Larger periods than the span produce no new collisions. The 64 small-box tests in [checks.py](checks.py) are additional diagnostics.
3. All terms are rotation scalars, including the triplet projectors and the map in (2). Every spin multiplet of 20 spin halves meets zero magnetization. The [vacuum contraction](../problem-98-correlations/vacuum.py) verifies the zero action on all nine singlets with either compatible free-spin configuration. The orbit differences also vanish there through a spectator triplet projector or a complete dimer spin. The remaining dimension is $\binom{20}{10}-2=184754$. Three conserved occupation bits at indices 1, 4 and 7 give eight sectors. In the second test the two coupled-basis indices of each entry determine whether to halve it, before the exact signed spin flip splits each sector into two parities.
4. For each symmetric integer parity matrix $B$, an integer factor $L$ is proposed. The verifier computes the entire residual $2^s B-LL^{\mathsf T}$ and requires strictly positive diagonal dominance on every row. [Large matrices](../problem-98-overlap/bounded_gram.py) use disk panels and split exact products. [Small matrices](../problem-98-continuation/compact_gram.py) use integer Gram checks. Positive definiteness survives the invertible basis congruences. No sign is certified by a floating-point eigenvalue.

## Reproduction

From this directory in a complete checkout of the pinned repository, keep all sibling Problem 98 directories. Use Python with assertions enabled. The reference installation had Python 3.12.14, NumPy 2.3.5, SciPy 1.18.1, SymPy 1.14.0, python-flint 0.9.0 and Clarabel 0.11.1. Provide at least 4 GB of temporary disk for serial checks. Performance and integer factor proposals can differ between BLAS implementations.

```sh
out=$(mktemp -d)
export VECLIB_MAXIMUM_THREADS=4 OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4
for name in edge coherence
do
  mkdir -p "$out/$name"
  python -B replay.py "$name" "$out/$name/proof.json" --positive --scratch "$out" --tile 512 || exit 1
done
python -B checks.py "$out/results.json" --reports "$out"
python -B controls.py
python -B limit.py "$out/limit.json"
cmp limit.json "$out/limit.json"
```

Use **`--positive`** for fresh positivity checks. Without it the replay regenerates the operators and compares matrix hashes only. It prints the mode and records `full_positivity` in each report. The [incidence](edge/proof.json) and [coherence](coherence/proof.json) reports include the sector and block hashes, denominators, residual margins, elapsed time and peak resident memory. [Combined summary](results.json) · [Negative controls](controls.py) · [Sources, search and limitations](log.md) · [Redacted activity record](trajectory.jsonl)

Original text is offered under CC BY 4.0 and original programs under the [repository license](../LICENSE-APACHE-2.0.txt).
