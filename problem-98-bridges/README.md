# Dimer stability through 0.615710 and vertical triplet squares at the target

Denis Titov, independent researcher. AI-assisted partial results for [Physics Commons Problem 98](https://openrsi.foundation/openrsi-physics/#task-frontier-ortho-dimer-3d), 6 December 2026.

The following estimates hold for **every state** on every periodic box with all three physical periods even and at least four. The first two use $h=0.09$.

* **Unrestricted stability.** For $0\le g\le 0.615710$ the dimer product is the unique ground state. The gap is at least $47193J/285398000000$ throughout this interval. The previous general result in [#264](https://github.com/OpenRSI-Foundation/physics-commons/issues/264) reached $0.615503$. The new gain in the rounded coupling is $0.000207$.
* **At $g=0.63$ itself.** If a state beats the dimer product, the mean number of fully occupied vertical squares must exceed $57/5000$ times the mean number of triplet dimers. Each such square needs two adjacent triplet dimers in one layer and the corresponding two in the next. This excludes, for example, arbitrary coherent superpositions of patterns without such squares, even if they contain arbitrarily large planar triplet clusters.
* **Fixing the planar exchange instead.** At $g=0.63$ the dimer product is the unique ground state with a uniform gap throughout $0\le h\le 0.041755$, improving the previous $0.041691$. This range does not reach $h=0.09$.

The second estimate gives [additional restrictions in space and in a single measurement](locality.md). For instance, at a [mean count of at least 510 triplet dimers](switch.md) a lower-energy state must have positive probability of **both** a planar and a vertical occupied square in the same pattern. The threshold is sufficient, with no claim of optimality. These results leave the unrestricted question at $(g,h)=(0.63,0.09)$ open.

## Definitions

Use the [stacked orthogonal-dimer geometry](../problem-98-mixed/proof.md). Strong dimers lie on plaquettes with lower-left corners $(x,y,z)$ satisfying $x\equiv y\pmod2$, on the rising diagonal for even $x+z$ and the falling diagonal otherwise. There are $N$ spin-half sites. The intradimer exchange is $J>0$, all planar nearest-neighbor bonds have exchange $gJ$, and all four bonds between aligned dimers in successive layers have exchange $hJ$.

Let $T_i=\mathbf S_{i,1}+\mathbf S_{i,2}$, $Q_i=\mathbf S_{i,1}\cdot\mathbf S_{i,2}+3/4$, and $D=\sum_i Q_i$. These $Q_i$ are commuting triplet projectors. With $B$ the planar exchange sum at unit strength and $V$ the sum of vertical $T_i\cdot T_j$ terms, put

$$
K=(H-E_D)/J=D+gB+hV,\qquad E_D=-3NJ/8.
$$

Every planar interaction can be grouped into directed triangles $T_i\cdot\mathbf S_{j,\alpha}$. The product of singlets is a zero eigenvector of $K$ and $D\succeq I$ on its orthogonal complement. On the dimer-centre lattice, with coordinates $((x-y)/2,(x+y)/2,z)$, define $W=\sum_{f\ {\rm vertical}}\prod_{i\in f}Q_i$. Count both vertical orientations, one square in each orientation per dimer. Squares may overlap.

## Two physical bounds

The [bulk fragment](bulk/bulk.json) at $t=153949/250000$ proves $K(t,h)\succeq-(63/500000)D$ before using any residual margin. The [vertical-square fragment](walls/bulk.json) at $g=0.63$ gives $K(0.63,h)\succeq(9/5000)D-(4/25)W$ at the same stage. Both use nine full dimers and two further spins. We extract a little more from each integer verification below. The strengthened conclusions are

$$
K(t,0.09)\succeq-\frac{617}{5000000}D,\qquad
K(0.63,0.09)\succeq\frac{57}{31250}D-\frac4{25}W.
$$

For the interval, use a second exact estimate at $q=h/2=9/200$. Write $u_i,v_i$ for the two corners of the plaquette off its strong diagonal, and $i^-,i^+$ for the aligned dimers one layer below and above. The eight-spin operator

$$
Z_i=4Q_i+T_i\cdot(\mathbf S_{u_i}+\mathbf S_{v_i}+T_{i^-}+T_{i^+})
$$

is positive semidefinite. On a central singlet it vanishes. On a central triplet the remaining six spins have total spin $r\le 3$, and angular momentum addition bounds the exchange below by $-(r+1)\ge-4$. Equivalently, [an integer test](star.py) verifies that the real symmetric $4Z_i$ is annihilated by $\prod_{j=0}^7(X-4j)$ and checks the translated Pauli identity. The two planar triangles are counted once, the vertical bonds twice. Thus $K(q,h)=q\sum_i Z_i+cD$ with $c=1-4q=41/50$. At zero planar coupling the two vertical neighbors have spin at most two, giving $K(0,h)\succeq(1-3h/2)D=(173/200)D$. This proves $K(g,h)\succeq cD$ on $[0,q]$.

For $q\le g\le t$ put $\sigma=617/5000000$ and $\lambda=(g-q)/(t-q)$. Affinity in $g$ gives

$$
K(g,h)\succeq [c-(c+\sigma)\lambda]D,\qquad
g_*=\frac{ct+\sigma q}{c+\sigma}=\frac{504958273}{820123400}=0.6157101150\ldots .
$$

The coefficient vanishes at $g_*$. Its value at $g=0.615710$ is $47193/285398000000>0$. The same interval and gap hold at all $0\le h\le0.09$. Average over the identity and the three Cartesian half-turns of all odd layers together. Every vertical bond has one end rotated, so the average sets $V$ to zero and leaves $B,D$ invariant. Interpolate with the original inequality to restore any intermediate $h$.

For the second result, absence of vertical squares means $\langle W\rangle=0$. The bound then gives $\langle K\rangle\ge (57/31250)\langle D\rangle$ on that subspace. This is an expectation bound. The subspace need not be invariant under the Hamiltonian.

## Why the local tests suffice

1. Expand every scalar exchange and symmetrized product into physical Pauli words with rational coefficients. Sum over the 32 symmetry images with weight $4/32$ each and all even translations. A $2\times2\times2$ cell contains four dimers. [The physical identity check](../problem-98-correlations/verify.py) compares the result to the specified $K$, including its constant. The periodic support test checks for collisions of sites on every relevant short even period. Periods larger than the coordinate span cannot cause new collisions.
2. In each coefficient file a row `[w,e,m,f,n]` adds $w/10^8$ times the difference of two observables. Each is a spin exchange, or identity at index zero, times spectator projectors on disjoint dimers selected by the mask. The [orbit test](../problem-98-overlap/overlap_verify.py) checks each cancellation and the normalization of $D$. Each of the nine positions separately sums to $D$. The bulk fragment adds $14/10^6$ per local triplet. The second fragment subtracts $1/5000$ per local triplet and adds $8/25$ times the mean of the products on masks 15 and 60. [The face test](verify_walls.py) reconstructs the four anchors of each image. It checks all eight classes of anchor parity, layer parity and direction. Each has weight $1/2$, so this term contributes $(4/25)W$ in the physical sum.
3. All terms are spin scalars. Each multiplet of 20 spin halves meets the zero-magnetization sector. In that sector the only omitted columns have all nine dimers in singlets and arbitrary compatible free spins. The [vacuum test](../problem-98-correlations/vacuum.py) contracts the parent with singlets. Each difference term vanishes there through a marked projector or a complete-dimer spin. The other diagonal terms vanish as well. The three passive dimers at zero-based indices 1, 4 and 7 have conserved occupations. There are eight masks, each split by signed spin reversal. This accounts for $\binom{20}{10}-2=184754$ nonvacuum dimensions per calculation.
4. For each integer parity matrix $M$ with denominator $q$, the [bounded-memory verifier](../problem-98-overlap/bounded_gram.py) checks the residual $2^k M-LL^\mathsf T$ of an integer factor proposal. The diagonal minus the sum of absolute off-diagonal entries is at least a strictly positive integer $m$ on every row. For the two smaller blocks the [small-matrix test](../problem-98-mixed/verify_mixed.py) uses $k=62-\texttt{scale_power}$ instead of the field `grid`. Eigenvalue estimates guide proposals only. The two [bulk](bulk/proof.json) and [vertical](walls/proof.json) reports give hashes, parities, dimensions, denominators, scales, margins, wall time and process peak RSS. Both include two blocks of order 37037.

### Quantitative use of the residual

The physical basis underlying $M/q$ has orthogonal columns. A singlet or zero-spin-projection triplet contributes squared norm two before rescaling. With $z$ such factors the [coupled basis](../problem-98-continuation/fusion.py) divides the column by $2^{\lfloor z/2\rfloor}$, leaving squared norm one or two. The [spin-flip basis](../problem-98-mixed/verify_mixed.py) combines at most two disjoint columns with coefficients of modulus one. Thus the Gram matrix of the final basis is bounded above by $4I$. The physical operator on this sector is bounded below by

$$
r=\frac{m}{4q\,2^k}
$$

times the physical identity. This bound extends to the other magnetizations by rotation invariance. At fixed passive mask, take the smaller value of $r$ over the two parities. The [exact margin test](surplus.py) checks that it dominates the sum of the following shares on every occupied subset of the three passive positions, in bit order.

* Bulk uses $(1,4,21)/10^7$.
* Vertical squares use $(105,30,105)/10^7$.

The all-singlet columns have zero charge. Subtract these shares times the respective passive triplet projectors from the local operators. They stay positive semidefinite. Each individual position sums to $D$, recovering $26/10^7$ and $240/10^7$ times $D$, respectively. With the vertical-only estimate at zero planar coupling, this raises the rounded bound from 0.615706 to 0.615708. Using the eight-spin estimate at $q$ then gives 0.615710. [Exact fractions](results.json)

## An additional interval at fixed $g=0.63$

Reuse the [paired certificate](../problem-98-correlations/paired/bulk.json) from the preceding work. This fragment has **ten full dimers and no free spins**. In the zero-magnetization sector the number of $+1$ triplets equals the number of $-1$ triplets. This leaves an even number $z$ of singlets and zero-magnetization triplets. All rescaled product columns now have squared norm one. The spin-flip columns have squared norm at most two. The residual bound on this fragment is therefore twice the conservative bound above.

Its passive positions are 4, 5 and 8. In each mask containing position 8 the lower bound on **both** parities is at least $28027/10^9$. Subtract this multiple of $Q_8$, which sums to the same multiple of $D$. The [position and margin test](interlayer.py) checks all 184755 basis indices and both the original and newly generated block reports. The resulting lift is $1/5000-28027/10^9=171973/10^9$. Dividing the shifted Hamiltonian by one plus this lift gives $K(x,y)\succeq0$ with

$$
(x,y)=(630186000,41500000)/1000171973.
$$

Write $G=63/100$. Interpolating with $(g_*,0.09)$ from the eight-spin estimate gives a nonnegative operator at $(G,h_*)$, where

$$
h_*=y+(9/100-y)\frac{x-G}{x-g_*}=\frac{24604495664837653}{589258638165868550}>0.041755.
$$

For $0\le h\le0.041755$, interpolate with the [isolated-layer bound](../problem-98-correlations/README.md) at $G$. The coefficient on $D$ is at least $(1-h/h_*)8849/796475>0$. [Exact fractions](interlayer.json) · [Additional 16-block replay](paired-replay.json)

## Reproduction

Clone the repository at the linked commit and run from this directory, keeping the sibling Problem 98 directories. Use Python with assertions enabled. The reference environment was Python 3.12.14, NumPy 2.3.5, SciPy 1.18.1, SymPy 1.14.0, python-flint 0.9.0 and Clarabel 0.11.1. Allow at least 4 GB of scratch space for serial integer tests. The two new certificate checks each peaked below 2.5 GB RSS. The separate paired test needs additional time and about 3 GB of memory when run on its own. Software versions and BLAS threading can affect resource use.

```sh
out=$(mktemp -d)
export VECLIB_MAXIMUM_THREADS=4 OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4
python -B review.py "$out" --scratch "$out" --positive --tile 512
python -B star.py
python -B controls.py
python -B locality.py
python -B occupation.py
python -B tori.py
python -B ../problem-98-correlations/replay.py "$out/paired" --scratch "$out" --only paired
python -B interlayer.py "$out/paired/paired.json"
python -B check_seam.py "$out/seam.json"
```

`review.py` regenerates both coefficient files per case from the pinned guides, checks the vacuum, lattice identity and per-position weights, reconstructs every matrix and compares hashes. **Use `--positive` to recompute all 32 positivity tests** and test the shares against fresh margins. Without that flag the script verifies identities and hashes and reads the archived margins. The fresh reports go to the output directory. `--only walls` and `--only bulk` select one calculation. The interlayer calculation reuses previously certified blocks. Run `python -B interlayer.py` without an argument to check the archived replay. Integer factor proposals can vary across libraries. If a fresh residual is too small to support the indicated per-position charge, stop and inspect that replay before relying on the quantitative refinement. The [separate test of the 23-spin construction](seam.md) has no role in the positive estimates. The [search record](log.md) and [redacted activity log](trajectory.jsonl) describe the numerical proposals.

## Benchmark and scope

Physics Commons [routes this problem to mathematical review](https://github.com/OpenRSI-Foundation/physics-commons/issues/239#issuecomment-7437894367). We also tested the separate OpenPhysics-Bench program. Its unmodified checker rejected the explicit input for $g=0.615710$ at **2,955,624,307 bytes**, above its 8 MiB limit. The file was rejected before a mathematical verdict. A separate small control at $g=0.567661$ passed at L3. No L3 or L4 is claimed for this new result. [Actual output](bulk/check_output.txt) · [Checker hash and control](bulk/official-bulk.json) · [Intermediate test before using the eight-spin estimate](bulk/benchmark-passive/official-bulk.json) · [Earlier test before use of the residual](bulk/benchmark-base/official-bulk.json)

To regenerate the large input, run `python -B export_bound.py bulk/bulk.json --write "$out/submission"`. With authorized access to the [benchmark](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-ortho-dimer-3d), run `python -I /path/to/check.py "$out/submission"`. No benchmark package files are distributed here.

Original code and certificates are covered by the [repository license](../LICENSE-APACHE-2.0.txt). Original text is offered under CC BY 4.0.
