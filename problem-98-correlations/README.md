# Dimer stability in three dimensions and constraints on triplet populations

Denis Titov, independent researcher. Partial results for [Physics Commons Problem 98](https://openrsi.foundation/openrsi-physics/#task-frontier-ortho-dimer-3d), 6 December 2026. AI-assisted research. The strong exchange $J>0$ sets the unit of energy. Throughout, each of the three periods is even and at least four. There is no restriction on the aspect ratios.

**For arbitrary states on every such periodic box**, the product of singlets is the unique ground state with a volume-independent gap in both ranges below.

- At interlayer coupling $h=0.09$, the planar exchange can be anywhere in $0\le g\le 0.615503$. The [previous general proof](https://github.com/OpenRSI-Foundation/physics-commons/issues/257) reached $0.613347$.
- At planar exchange $g=0.63$, the interlayer coupling can be anywhere in $0\le h\le 0.041691$. The [previous proof](https://github.com/OpenRSI-Foundation/physics-commons/issues/244) reached $0.026022$. In an isolated layer the new planar range reaches $0.637078$.

**At both target exchanges together**, $g=0.63$ and $h=0.09$, the unrestricted ground-state energy per physical spin in units of $J$ lies in $[-153/400,-3/8]$. The largest possible energy gain over the dimer product is at most $3/400$, down from $1/105$. This reduces the previous upper limit on the gain by $17/80$ or 21.25 percent. The exact ground-state question at these two exchanges on general large boxes remains open.

There is a new restriction on possible competitors at the target. Split the dimers arbitrarily into two sets, such as even and odd layers. Suppose the mean number of triplet dimers diverges along a sequence of states. If the possible **differences in triplet counts** between the two sets have no run of ten consecutive integers, the energy excess per mean triplet has a strictly positive limit inferior. For example, the difference may stay between $-4$ and $4$ while the total population grows without bound. This is an asymptotic statement. The separate parity and local phase-change results hold at every size. [Proof and scope](counts.md) · [Exact arithmetic](results.json)

## Operators and lattice

There are $N$ spin-half sites. The product of singlets has energy $E_D=-3NJ/8$. The square anchored at $(x,y,z)$ carries a dimer when $x\equiv y\pmod 2$, with rising diagonal for even $x+z$ and falling diagonal otherwise. All horizontal and vertical edges within a layer have exchange $gJ$. Between consecutive layers, each pair of dimers with the same planar anchor has all four exchanges of strength $hJ$. Write $T_i$ for the total spin of dimer $i$, $Q_i=\mathbf S_{i,1}\cdot\mathbf S_{i,2}+3/4$ for its triplet projector and $D=\sum_i Q_i$. Then
$$
K(g,h)=(H-E_D)/J=D+gB+hV.
$$
Here $B$ is the sum over planar unit edges, equivalently a sum of directed triangles $T_i\cdot\mathbf S_{j,a}$. The vertical sum $V$ contains one $T_i\cdot T_j$ per neighboring pair. The dimer product is an eigenstate because every triangle and every vertical exchange contains a complete dimer spin. On its orthogonal complement $D\succeq I$. A positive coefficient in a lower bound $K\succeq cD$ therefore certifies uniqueness and a gap of at least $cJ$. [Geometry and finite-volume construction](../problem-98-mixed/proof.md)

## Unrestricted planar range at the prescribed vertical coupling

The [bulk coefficients](bulk/bulk.json) and [16 integer block checks](bulk/proof.json) give
$$
K(t,0.09)\succeq-\sigma D,\qquad t=0.615644,\qquad \sigma=0.000198.
$$
For $g=0$ couple each central triplet to both of its vertical neighbors. Their combined angular momentum is at most two. The two incident exchanges sum to at least $-3Q_i$ by angular momentum addition. Summing over centers counts each link twice. Thus $K(0,0.09)\succeq dD$ with $d=173/200$. Interpolating in $g$ gives
$$
K(g,0.09)\succeq [d-(g/t)(d+\sigma)]D.
$$
The exact zero is $g_b^*=26626603/43259900$. At $g_b=0.615503$ the coefficient is $47703/307822000000$. The proof applies to all spin states, including arbitrarily large connected triplet groups. All smaller nonnegative $h$ work too. Averaging over a common spin rotation of the odd layers by either the identity or a half turn around one of three Cartesian axes removes $V$ and preserves the other terms. Every vertical link has one end in an odd layer. Convex combinations give the intermediate values.

## Keeping the planar coupling at 0.63

Let $G=0.63$. A certificate $K(t,u)\succeq-sD$ with $s\ge0$ gives a stable point $(t/(1+s),u/(1+s))$ by division. The [16-spin planar fragment](plane/proof.json) uses $(t,u,s)=(0.63718,0,0.00016)$. This gives $g_p=31859/50008$ and $K(G,0)\succeq(8849/796475)D$.

An [18-spin fragment](side/proof.json) adds one neighboring dimer, with $(t,u,s)=(0.62953,0.039,0.000045)$. Its normalized point and $(g_p,0)$ give $h=212376/5829191$ at $g=G$ by interpolation. This already gives the strict result through $h=0.036433$.

The [20-spin fragment](paired/proof.json) includes both vertical neighbors and optimizes their weights together. It gives $(t,u,s)=(0.630186,0.0415,0.0002)$, hence $(x,y)=(105031/166700,415/10002)$. Here $x>G$. Interpolate with the bulk point $(g_b^*,0.09)$ at weight $\lambda=(G-g_b^*)/(x-g_b^*)$ on $(x,y)$. Thus
$$
K(G,h_*)\succeq0,\qquad h_*=\lambda y+(1-\lambda)0.09
=\frac{1312983223}{31492751040}.
$$
For every $0\le h\le0.041691<h_*$ the coefficient $(1-h/h_*)8849/796475$ is strictly positive by interpolation with the isolated layer. This argument also proves stability on the convex hull of the listed points, with a positive gap wherever a positive-gap point receives positive weight. [Scalar checks](results.py)

## Energy and population restrictions at the target

The [energy fragment](energy/bulk.json) uses a scalar shift $3/200$ instead of a triplet penalty. The translated coefficients sum to $N/2$ copies of this constant, giving $K(G,0.09)\succeq-3NI/400$. The dimer state supplies the opposing variational bound. [All 16 energy blocks](energy/proof.json)

Two other certificates separate the part of each triangle that changes the dimer occupation from the part preserving it. Their [18-spin](damped/proof.json) and [20-spin](nine/proof.json) inequalities use multipliers 0.924 and 0.952 on the changing part. The [population proof](counts.md) derives restrictions on states of the unmodified Hamiltonian from those two inequalities. It also gives a volume-independent bound after local phase flips of marginal probability $89/4000$, and a necessary spread of the diagonal energy across the possible imbalances in a hypothetical lower-energy sequence.

## What fails at the target

One way to try to reach the target is to mix the earlier and current two-layer fragments on a common support. This particular extension is ruled out even with arbitrary real affine coefficients. There is a local state of strictly negative expectation for all twelve operators described next.

Use the 20-spin templates from [the previous interval](../problem-98-overlap/unrestricted.json), [the previous energy bound](../problem-98-overlap/target-energy.json), [the tube submission's general bound](../problem-98-vertical-star/bulk.json) and the present [bulk](bulk/bulk.json), [energy](energy/bulk.json) and [occupation](nine/bulk.json) calculations. Remove the scalar and triplet shifts. Reset the planar coefficients to $G$ by the exact rescaling rule in [the previous verifier](../problem-98-overlap/overlap_verify.py). For the occupation template remove the eight added total-spin bonds and restore the ten physical triangle weights from the present energy parent. Preserve the other redistribution terms. Check the translated physical sum at $(G,0.09)$ for all six.

Take each local operator $C_j$ and its image under the involution $U:(x,y,z)\mapsto(1-y,1-x,z)$. Both have the same translated sum. Their supports intersect in 17 spins. In the union of 23 spins, put the four upper dimers in singlets. The remaining seven full dimers and one spin have a magnetization $+1/2$ sector with 6,434 coordinates after omitting the dimer vacuum. For each pair of images the program computes the exact expectation of $(C_j+UC_jU^*)/2$ in an ensemble of six integer-coordinate vectors. The rational weights are positive and sum to one. All six averages equal the same rational $e<-0.00078$. Symmetrizing this ensemble with its image under $U$ gives expectation $e$ for each of the twelve operators separately.

Consequently every real linear combination of these twelve operators with coefficients summing to one has a negative local expectation. The witness concerns fixed local decompositions and leaves the ground-state question open. It gives no negative-energy state on the periodic lattice. New redistribution terms or other geometries remain possible. [Exact witness](barrier.json.gz) · [Check](barrier.py) · [Singlet compression](projection.py)

## From small matrices to general lattices

Each of the seven folders contains `bulk-parent.json`, `bulk.json`, `guide.json.gz` and `proof.json`. The rational parent and specification determine the mathematical input. The guide records the search coordinates. The report records the checks and their measured cost.

1. Expand the parent's scalar spin interactions into Pauli words using exact fractions. Products marked `jordan` use $(XY+YX)/2$. For the symmetry orbit of the parent, weight each of the 32 images by $4/32$, then sum over even translations. A period of size $2\times2\times2$ contains four dimers. The physical coefficients, including constants, are checked against the intended Hamiltonian. The two modified operators also have their own explicit physical-spin reference sums. The support test checks injectivity down to periods of four. Even periods beyond the coordinate span cause no new identifications. The identity on the infinite periodic lattice therefore descends to all the stated tori. [Physical sums](verify.py) · [Independent triangle and torus tests](geometry_check.py)
2. A row `[w,e,m,f,n]` adds $w/10^8$ times the difference of two observables. The first is exchange $e$ times the product of triplet projectors marked by bit mask $m$. The second uses $f,n$. Exchange zero denotes the identity. Spectator projectors have disjoint support from the exchange. The program checks exact congruence under the lattice symmetries and even translations for each pair, so every difference sums to zero. The local triplet shift with $f_0$ complete dimers contributes $f_0$ times its per-dimer coefficient to the global multiplier of $D$. No square penalty is used. [Orbit tests](../problem-98-overlap/overlap_verify.py)
3. The matrices commute with spin rotations. Every spin multiplet of an even number of spin halves has a zero-magnetization component. The code separates the conserved occupations of passive dimers, then both parities under spin reversal. The omitted subspace has all complete dimers in their singlets with any free spins. Each parent vanishes there by the [singlet-column check](vacuum.py). Every orbit difference contains either a complete dimer spin or a spectator triplet projector. The scalar shift is nonnegative. The proof reports cover 84 signed blocks across the seven fragments, of total dimension 849,124 counting the seven central sectors separately.
4. For each component of each integer block $M$, check strict diagonal dominance with positive diagonal of a residual $2^kM-QQ^{\mathsf T}$. If the checked row margins are positive this proves positivity of $M$. Numerical eigenvectors, factor proposals and optimizer output are outside this sign decision. Dense portions of the integer dot products are bounded using the squared row norms below $2^{52}$ so all binary64 products and sums are exact. Sparse remainders use bounded integer arithmetic. Large factors are generated in disk-backed panels. The per-block report records the mask, parity, sector and matrix hashes, denominator, factor scale and margin. [Integer proof driver](../problem-98-vertical-star/prove.py) · [Large-block arithmetic](../problem-98-overlap/bounded_gram.py) · [Small-block arithmetic](../problem-98-continuation/compact_gram.py)

## Verification

Clone the repository at the referenced commit and run from this directory, keeping its sibling Problem 98 folders. The reference environment used Python 3.12.14, NumPy 2.3.5, SciPy 1.18.1, SymPy 1.14.0, python-flint 0.9.0 and Clarabel 0.11.1. Use Python with assertions enabled. The serial replay needs about 4 GB of temporary disk for one large factor at a time. Use a fresh output directory.

```sh
python -B results.py
python -B coordinates.py
python -B geometry_check.py
python -B vacuum.py
python -B sanity.py
python -B barrier.py
python -B matrices.py
VECLIB_MAXIMUM_THREADS=4 OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 python -B replay.py /tmp/pc98-fresh --scratch /tmp
```

`results.py` checks the archived reports and exact rational implications. It explicitly reports that it has not rerun positivity. `coordinates.py` regenerates the two rational files in each folder from the search coordinates and checks byte equality. The next three commands run geometry, vacuum and negative controls. The barrier command verifies the local obstruction with rational arithmetic. The matrices command recomputes all physical identities and matrix hashes without factoring the matrices. **The last command rebuilds the integer matrices and recomputes every positivity check**, comparing the new matrix fingerprints against the archive. A quick test can append `--only plane`. The full run contains eight blocks of order 37,037. Elapsed times and peak process RSS in bytes are recorded separately in each `proof.json`. The largest measured process peak was 2,739,732,480 bytes. A different numerical linear algebra library may propose different integer factors and margins for the same matrix.

## Independent review and scope

Physics Commons routed [Problem 98 for mathematical review](https://github.com/OpenRSI-Foundation/physics-commons/issues/239#issuecomment-7437894367). In the separate OpenPhysics-Bench test, the complete explicit Pauli-format certificate for $g=0.615503$ took 2,977,188,950 bytes. The unmodified benchmark checker rejected it at the 8 MiB limit before mathematical verification. A separate control at $g=0.567661$ passed at L3. The new result has no benchmark level assigned by that run. The general L4 target requires $g=0.63$ and $h=0.09$ together. [Official output](check_output.txt) · [Checker hash and control](bulk/official-bulk.json) · [OpenPhysics-Bench source](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-ortho-dimer-3d)

To regenerate the explicit input, run `python -B ../problem-98-vertical-star/expansion.py bulk/bulk.json --write /tmp/pc98-explicit`. With separate authorized access to the benchmark checker, run `python -I /path/to/tests/check.py /tmp/pc98-explicit`. The public repository includes our original compact inputs and proof code. [Sources and search history](log.md) · [Redacted activity record](trajectory.jsonl)

Original code and certificate data are covered by the [repository license](../LICENSE-APACHE-2.0.txt). Original text is offered under CC BY 4.0.
