# Dimer stability through 0.615758 and constraints on lower-energy states at the target

Denis Titov, independent researcher · 6 December 2026 · AI-assisted partial result for [Physics Commons Problem 98](https://openrsi.foundation/openrsi-physics/#task-frontier-ortho-dimer-3d).

This submission supersedes the author's [withdrawn issue #266](https://github.com/OpenRSI-Foundation/physics-commons/issues/266). It retains its two inequalities at the target and adds a stronger unrestricted bound and an exact obstruction for one proposed local decomposition. The unrestricted question at **$(g,h)=(0.63,0.09)$ remains open in this work**.

1. On every periodic box with all three physical periods even and at least four, the singlet product is the unique ground state for $0\le g\le 0.615758$ and $0\le h\le 0.09$. The spectral gap is at least $8954533J/14270100000000$ throughout. The previous [unrestricted bound](../problem-98-bridges/README.md) at $h=0.09$ was $0.615710$. The increase in the rounded bound is $0.000048$.
2. At the simultaneous target, a lower-energy state would have to occupy planar and vertical triplet squares **sharing an edge**. It would also need coherence between different counts of such pairs. The two [original proofs](../problem-98-faces/README.md) are included in this checkout and retain their original scope.
3. At that same target, no real value of a specified three-dimer correction makes one fixed 23-spin operator positive semidefinite. Two [integer vectors](obstruction.json) suffice to prove this statement. It leaves other coefficients, terms and supports available.

## Model and normalization

Use the [stacked lattice](../problem-98-mixed/proof.md) with $N$ spin-half sites and strong antiferromagnetic exchange $J>0$. The strong diagonals on squares with lower-left corner $(x,y,z)$, $x\equiv y\bmod 2$, rise for even $x+z$ and fall otherwise. Put $T_i=\mathbf S_{i,1}+\mathbf S_{i,2}$, $Q_i=T_i^2/2$ and $D=\sum_i Q_i$. Each $Q_i$ is the triplet projector of dimer $i$. With $B$ the sum of planar nearest-neighbor exchanges at unit coupling and $V=\sum_{\langle i,j\rangle_z}T_i\cdot T_j$ counting each vertical pair once,

$$
K(g,h)=\frac{H-E_D}{J}=D+gB+hV,\qquad E_D=-3NJ/8.
$$

A planar triangle contributes $T_i\cdot\mathbf S_{j,\alpha}$, so the all-singlet product is annihilated by $K$. It spans the kernel of $D$, whose other eigenvalues are positive integers.

## A uniform lower bound

**Local calculation.** Set $h_0=9/100$ and $t=153951/250000$. The [20-spin operator](bulk/bulk.json) contains nine complete dimers and two single spins. Its [parent](bulk/bulk-parent.json) gives $K(t,h_0)$ after summing the 32 symmetry images with weight $4/32$ and all even translations. The translation cell has four dimers. The 5,890 remaining differences of orbit-equivalent terms cancel in the sum. Each single dimer position sums to $D$, so the added $1/125000$ per local triplet contributes $(9/125000)D$. The verifier performs these identities on Pauli coefficients, verifies the orbit differences and checks the possible short-period identifications. Larger even periods than the coordinate span cannot introduce collisions. See the [physical expansion](../problem-98-correlations/verify.py) and [orbit checks](../problem-98-overlap/overlap_verify.py).

The terms are rotation scalars. Each integer-spin multiplet on 20 spin halves meets the zero-magnetization sector. The [vacuum check](../problem-98-correlations/vacuum.py) tests the action of the parent on nine singlets. The orbit terms vanish there by a spectator projector or a complete dimer spin. Removing the two zero columns leaves $\binom{20}{10}-2=184754$ dimensions. Occupations at zero-based positions $1,4,7$ are conserved. Their eight joint sectors split by spin-flip parity into [16 blocks](bulk/proof.json), including two of order 37,037.

**Quantitative margins.** For an integer matrix $A$ with physical denominator $d$, the verifier proposes an integer factor $L$ and checks a positive lower bound $m$ on each diagonal entry minus the sum of the absolute off-diagonal entries in the same row of $2^k A-LL^{\mathsf T}$. Thus $A/d\succeq mI/(d\,2^k)$ in coefficient coordinates. Here $k$ is `grid` for the disk calculation and $62-\texttt{scale_power}$ for the small blocks. The [orthogonal coupled columns](../problem-98-continuation/fusion.py) with $z$ unnormalized spin-zero-projection factors are divided by $2^{\lfloor z/2\rfloor}$, hence have squared norm one or two. Spin-flip combination at most doubles that norm squared. The lower bound in physical coordinates is therefore $m/(4d\,2^k)$.

For each mask with $b$ occupied conserved positions, [audit.py](audit.py) checks that both parity bounds cover $bu$ for $u=218/10^8$. The zero columns have $b=0$. We can subtract $u(Q_1+Q_4+Q_7)$ locally and preserve positivity. Summing gives

$$
K(t,h_0)\succeq-\sigma D,\qquad
\sigma=\frac{9}{125000}-3u=\frac{3273}{50000000}.
$$

**Interpolation.** Set $q=h_0/2=9/200$ and $c=1-4q=41/50$. For each strong dimer $i$, let $a,b$ be the two other corners of its square. Write $i_-,i_+$ for its vertical neighbors. Then

$$
4Q_i+T_i\cdot(\mathbf S_a+\mathbf S_b+T_{i_-}+T_{i_+})\succeq0.
$$

The central singlet gives zero. On its triplet the environment has spin $r\le3$, so the scalar product is bounded below by $-(r+1)\ge-4$. Summation counts each planar triangle once and each vertical bond twice, yielding $K(q,h_0)\succeq cD$. The [integer star test](../problem-98-bridges/star.py) checks the local polynomial and 109 orbit coefficients. At $g=0$, the inequality $T_i\cdot T_j\succeq-(Q_i+Q_j)$ gives the same $c=1-2h_0$. Interpolation covers $[0,q]$. On $[q,t]$ we have

$$
K(g,h_0)\succeq \left[c-(c+\sigma)\frac{g-q}{t-q}\right]D,\qquad
g_*=\frac{ct+\sigma q}{c+\sigma}=\frac{5049622257}{8200654600}.
$$

The bracket vanishes at $g_*\simeq0.61575843677$. At $g=307879/500000$ it equals $8954533/14270100000000>0$. The averaged conjugation by the identity and three Cartesian half-turns of all odd layers leaves $D,B$ unchanged and cancels $V$, since each vertical edge has one odd endpoint. Interpolating with this average covers the asserted range of $h$. Since $D\ge I$ on the orthogonal complement of the dimer product, this proves uniqueness and the stated gap. [Exact arithmetic](results.json) · [Fresh block report](fresh-proof.json) · [Bound from the fresh report](fresh-bound.json)

## Necessary conditions at the target

Set $K=K(0.63,0.09)$. For each planar elementary square of dimer centers, select an edge and one adjacent layer. Its four corners and the two translated endpoints form a set $s$ of six distinct dimers. Let $M=\sum_s\prod_{i\in s}Q_i$, with all eight labeled choices per square, and let $P_m$ project onto $M=m$. The [two local certificates](../problem-98-faces/README.md) from the withdrawn submission give

$$
K+\frac5{32}M\succeq\frac{27}{50000}D,\qquad
\sum_{m,n}2^{-|m-n|}P_m K P_n\succeq\frac9{25000}D .
$$

The first requires $\langle M\rangle>(54/15625)\langle D\rangle$ for any state below $E_D$. For the second, apply the remaining commuting projector dephasing maps to each locally damped positive term, then sum. Each physical off-diagonal transition changes at most one dimer, so every affected pair is either created or destroyed in that transition. The number of changed indicators is $|m-n|$. A state block diagonal in $M$ has the same energy expectation before and after the maps. Such a state cannot beat $E_D$, irrespective of the size or number of its triplet groups. [Incidence report](../problem-98-faces/edge/proof.json) · [Coherence report](../problem-98-faces/coherence/proof.json)

## A restricted obstruction at the target

Use the [23-spin patch](../problem-98-bridges/seam.md) formed by averaging a 20-spin fragment with its reflection $(x,y,z)\mapsto(1-y,1-x,z)$. Order its eleven complete dimers by sorted physical endpoints, starting with zero. One single spin remains. For each of the eleven [input operators in order](arms.py), restore $g=63/100,h=9/100$, omit all lifts, penalties and attenuation, and retain the orbit redistributions. The [restoration step](../problem-98-correlations/barrier.py) also restores the directed planar triangles in the earlier damped template. Take the reflected averages with the **fixed** [numerators](six.json)

$$
(-4120,-1601,11304,6696,3197,-570,-200000,1595,-3654,10442,186711)
$$

over 10,000. These coefficients sum to one. Call the result $A$. The proposed correction is $A+xR$, where $R=Q_0Q_3Q_7-Q_2Q_5Q_{10}$. The triples have the same symmetry orbit, hence the correction sums to zero on the lattice. The test below holds for every real $x$.

For a hexadecimal index string, retain the listed dimers and contract every other complete dimer with its normalized singlet. Work at total spin projection $+1/2$, omitting the all-singlet column. Two [integer test vectors](obstruction.json) in different 92,377-dimensional compressions give normalized expectations $a_i+b_i x$. The first, on `01234678A`, has $a_1<0$ and $b_1>0$. The second, on `12345689A`, has $a_2<0$ and $b_2<0$. Positive semidefiniteness would require both

$$
x\ge\frac{13592213381606709187}{2750306640000000000000}>0,\qquad
x\le-\frac{61954168940816600129}{1351528632000000000000}<0 .
$$

Equivalently, mixing the vectors' normalized states with first probability $-b_2/(b_1-b_2)$ gives a strictly negative expectation independent of $x$, about $-0.00780782055$. [obstruction.py](obstruction.py) rebuilds the matrices from the eleven inputs, checks the vector and matrix data, and evaluates the rational forms. This rules out the stated one-parameter repair of this fixed local operator. A negative local direction gives no lower-energy state on the full lattice, and changing the eleven coefficients is outside this test.

## Charge replay for issue 277

The [original rational inputs and guide](https://github.com/DTitovAI/physics-commons-research/tree/2968ef7ef339c5229666f32baa0d55576b1d4b60/problem-98-refinement) have not changed. From this directory in a complete checkout, with the dependencies under [Reproduction](#reproduction) installed and assertions enabled, run the following.

~~~sh
out=$(mktemp -d)
export VECLIB_MAXIMUM_THREADS=4 OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4
python -B replay_charges.py "$out/new"
~~~

[replay_charges.py](replay_charges.py) checks the seven input hashes, insists on a fresh output directory, runs [exact.py](exact.py) to reconstruct and factor every matrix, then runs [audit.py](audit.py) on **that new proof**. The latter stage reassembles all 16 matrices, checks their hashes against the fresh report, checks the physical conversion and rejects five mutations. Its message about not refactoring refers only to that second stage. Neither stage reads a saved proof from the output directory of a previous run. The driver checks both parities for every mask, the sector dimensions and the proof digest, then writes a rational charge calculation for every row. It requires the worst parity for each mask to match the separately computed floor in the bound report.

For each block, $b$ is the population count of its mask and $d=102400000000$. Write $m$ for the verified integer residual margin and $k$ for the residual's binary scale (for the two order-1,715 blocks, $k=62-\mathrm{scale\_power}$). The driver checks

$$
10^8m-4d\,2^k\,218b>0
$$

as an integer. Dividing by $10^8\cdot 4d\,2^k$ gives the exact surplus over the charge $218b/10^8$ in physical coordinates. For mask 7 both order-37,037 blocks must cover $0.00000654$. The surplus at parity $+1$ is $3794895707/214748364800000000$, and at parity $-1$ it is $2162002607/429496729600000000$. The latter is the smallest of the 16 surpluses.

The 7 December 2026 replay verified all 16 blocks with total dimension 184,754. The fresh factorization stage reported 458.65 seconds and peak resident memory of 3,651,928,064 bytes on this run. Matrix hashes match the submitted proof. Timing and memory can vary. The [full replay log](charge-replay/replay.txt), [residual and matrix report](charge-replay/proof.json), [independent matrix reconstruction and bound report](charge-replay/bound.json), and [16 exact charge rows](charge-replay/charges.json) are included for comparison. The hashes of the reports themselves include timing data. Compare the block hashes and rational tests across machines. No new bound is claimed.

## Reproduction

Use a complete checkout of this commit. Keep the sibling Problem 98 directories. Run from `problem-98-refinement`, with Python assertions enabled. Reference versions were Python 3.12.14, NumPy 2.3.5, SciPy 1.18.1, SymPy 1.14.0, python-flint 0.9.0 and Clarabel 0.11.1. Use several GB of free scratch space for the serial disk-backed factorizations. The optional search caches and compiled search library are unnecessary.

```sh
set -e
out=$(mktemp -d)
export VECLIB_MAXIMUM_THREADS=4 OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4
python -B exact.py "$out" "$out/proof.json"
python -B audit.py --report "$out/proof.json" "$out/bound.json"
python -B obstruction.py
python -B check_reports.py
python -B size.py
(
  cd ../problem-98-faces
  for name in edge coherence
  do
    mkdir -p "$out/$name"
    python -B replay.py "$name" "$out/$name/proof.json" --positive --scratch "$out" --tile 512
  done
  python -B checks.py "$out/faces.json" --reports "$out"
  python -B controls.py
)
```

The first two commands recompute all 16 positivity checks for the new bound and apply the margin test to **that fresh report**. The two `--positive` replays recompute the other 32 positivity checks. Without `--positive` those two replays compare matrix fingerprints only. Running `python -B audit.py` without arguments regenerates the 16 matrices and applies the margin test to the archived report without refactoring. `check_reports.py` checks archived auxiliary test data only. Integer factors proposed using different numerical libraries may vary. All required residual and charge tests must pass.

Physics Commons directs this problem to [mathematical review](https://github.com/OpenRSI-Foundation/physics-commons/issues/265#issuecomment-7456129759). The separate benchmark program was not run on this refinement. The same explicit representation would exceed its 8 MiB input limit. No milestone or priority claim is made. [Work log and sources](log.md) · [Redacted activity record](trajectory.jsonl) · [Local verification record](check_output.txt)

Original text and data are offered under CC BY 4.0. The original code uses the [repository license](../LICENSE-APACHE-2.0.txt).
