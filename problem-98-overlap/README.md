# Dimer stability and four-dimer squares in the stacked orthogonal-dimer model

Denis Titov, independent researcher, 5 December 2026. AI-assisted supplement to [Physics Commons issue 239](https://github.com/OpenRSI-Foundation/physics-commons/issues/239#issuecomment-7438488633).

We set the strong intradimer exchange $J=1$ and fix the interlayer exchange at $h=0.09$. The results below apply to every periodic box with three even side lengths of at least four, with arbitrary spin states. Let $N$ denote the number of spin-half sites. The product of singlets on the strong bonds has energy $E_D=-3N/8$. At $0\le g\le\mathbf{0.612047}$ we certify that this product is the unique ground state with a positive volume-independent gap. At the physical target $g=0.63$ we bound its possible energy disadvantage and the local structure of any competitor. The unrestricted ground-state question at the target remains open. [Hamiltonian and geometry](../problem-98-mixed/proof.md) · [Earlier interval through 0.602607](../problem-98-continuation/README.md)

## What a competitor at 0.63 must contain

For a strong dimer $i$, its triplet projector is $Q_i=\mathbf S_{i,1}\cdot\mathbf S_{i,2}+3/4$. Set $D=\sum_i Q_i$ and let $P=\sum_\square\prod_{i\in\square} Q_i$, with one square per elementary face in each layer of the dimer-center lattice. Each face uses four strong dimers and thus eight physical spins. Overlapping squares count separately. The projectors in these definitions commute even for overlapping squares.

Two 16-spin certificates yield operator inequalities at the physical couplings,

$$
H-E_D \succeq D/72-P,\qquad
H-E_D \succeq 2P/5-9D/25.
$$

Taking expectations shows that every lower-energy state must satisfy $\langle D\rangle/72<\langle P\rangle<9\langle D\rangle/10$. For a state supported on configurations with no fully occupied elementary square, the energy exceeds the dimer reference by at least $\langle D\rangle/72$. Arbitrarily long connected groups and coherent superpositions are allowed. This is an energy estimate on a subspace. The Hamiltonian can create a square from a square-free configuration. At high occupation one also has $P\succeq4D-3N/2$, by counting missing vertices on each square. A state with energy below the reference must therefore have mean triplet occupation below $30/31$ of all dimers. [Lower square certificate](square-lower.json) · [Integer check](square-lower-proof.json) · [Upper square certificate](square-upper.json) · [Integer check](square-upper-proof.json)

## Unrestricted bounds

The unrestricted 20-spin certificate uses nine complete dimers and two additional spins. At the rational coupling $t=612339/1000000$ it proves $H(t,h)-E_D\succeq-\sigma D$, with $\sigma=2061/5000000$. At zero planar coupling the vertical Hamiltonian obeys $H(0,h)-E_D\succeq(173/200)D$. For the latter estimate, a triplet dimer couples to the sum of at most two neighboring spin-one operators on its vertical line. Their total spin is at most two, so angular-momentum addition bounds the centered sum of incident bonds below by $-3Q_i$. Each vertical bond is counted twice.

Since $H$ is affine in $g$, the lower bound on $H(x,h)-E_D$ is $[(1-x/t)\,173/200-(x/t)\sigma]D$ for $0\le x\le t$. It is nonnegative through the exact endpoint $x_*=105934647/173082440$ and strictly positive on the complement of the dimer vacuum at the rounded-down value **0.612047**. The smallest eigenvalue of $D$ on that complement is one, giving the uniform gap. [Coefficient file](unrestricted.json) · [Integer verification](unrestricted-proof.json) · [Exact endpoint calculation](reproduce.py)

At $g=0.63$ a separate 20-spin certificate bounds the physical energy per spin by

$$
-323/840\ \le\ E_0/N\ \le\ -3/8 .
$$

The upper bound is attained as an expectation by the dimer product. For the lower bound the certified local scalar shift is $2/105$. The translated weights sum to $N/2$, so any state can gain at most $1/105$ per spin. The preceding estimate was $1/60$. For $x_*\le x\le0.63$, linear interpolation bounds the maximum gain per spin by $(x-x_*)/[105(0.63-x_*)]$. [Energy certificate](target-energy.json) · [Integer verification](target-energy-proof.json)

The certified three-dimensional endpoint exceeds 0.611885758159. The preceding separation theorem rules out every positive decomposition using only individual layers and vertical columns above that number. The present certificate includes fragments spanning both types of support. [Earlier separation theorem](../problem-98-sparse-dimers/separation.md)

## Keeping the planar exchange at 0.63

Write the shifted Hamiltonian as $H(g,h)-E_D=D+gB+hV$, where $B$ and $V$ are the planar and vertical exchanges with coefficient one. An independent 16-spin planar fragment with eight complete dimers certifies $D+0.63B\succeq\alpha D$ with $\alpha=41/5000$. It follows that all isolated layers have the dimer ground state through the exact planar exchange $0.63/(1-\alpha)=350/551$ (0.635208 rounded down). This proves a positive uniform gap at $g=0.63$ for isolated layers. In a stack with the original $h=0.09$, a state below the dimer energy must have more than 41/900 adjacent vertical pairs of triplets per triplet in expectation. Indeed $T_i\cdot T_j\succeq-2Q_i Q_j$ on each vertical bond, and every such bond is counted once. In particular a state supported on configurations without any vertically adjacent pair obeys the planar energy bound even at full interlayer coupling. [Planar certificate](planar-target.json) · [Integer verification](planar-target-proof.json)

At exactly $g=0.63$ the singlet product is a ground state for every $0\le h\le\mathbf{0.026022}$. The target of the original three-dimensional problem uses $h=0.09$. To obtain the stated interval, use $B\succeq-(1-\alpha)D/0.63$ to continue the certified $t$ inequality to $g=0.63$. At $h=0.09$ this gives a triplet coefficient of at least $-\sigma-(0.63-t)(1-\alpha)/0.63$. At $h=0$ the coefficient is $\alpha$. An 18-spin fragment with a neighboring vertical dimer proves a positive triplet coefficient of $11/10000$ directly at $h=1/50$. [Positive mixed-layer certificate](coupled-positive.json) · [Integer verification](coupled-positive-proof.json). The additional mixed-layer certificate gives a triplet coefficient of at least $1/100000$ at $h=13/500$. [Mixed-layer certificate](weak-layer-target.json) · [Integer verification](weak-layer-target-proof.json). All these bounds on the same triplet observable interpolate linearly in $h$. From any positive coefficient $a$ at a given $h$ the vertical three-dimer estimate also allows an increase of $2a/3$ in $h$. The exact rational calculation takes the strongest of these implications and rounds the displayed value down. [Endpoint calculation](result-summary.json) · [Independent physical bond reconstruction](layer_identity.py)

The shifted Hamiltonian is affine in both exchanges. The whole line segment joining $(g,h)=(0.63,0.026022)$ and $(0.612047,0.09)$ therefore gives stable couplings. For example, at interlayer exchange 0.05 the dimer product remains a ground state on the stack up to a planar exchange of 0.623271, rounded down. Smaller planar exchanges at the same fixed interlayer exchange follow by interpolation with $g=0$.

On 4 December 2026 a separate planar certificate reported 0.6085 on even square tori of side at least 12. Its authors note that they found 0.5914 in the 2002 planar cluster calculation by Löw and Müller-Hartmann. We consulted the newer result after the planar search started. This comparison concerns the two-dimensional model. [2026 planar result](https://github.com/05oz/certify/blob/main/ssm/note.md) · [Löw and Müller-Hartmann](https://arxiv.org/abs/cond-mat/0104385)

## How the certificates imply all-volume statements

The interval, energy and occupation bounds also apply at every smaller antiferromagnetic interlayer exchange $0\le h\le 0.09$. Rotate every odd layer by the identity or by a half turn about one of the three Cartesian axes and average the four inequalities. Each planar exchange, $D$ and $P$ is invariant. On an even periodic stack exactly one end of every vertical bond is rotated. The four rotation matrices sum to zero, so their average gives the $h=0$ Hamiltonian. Convex combinations with the original inequality give all intermediate values of $h$.

The parent operators specify the physical exchanges and earlier redistribution terms. When the planar coupling changes, the verifier rescales its physical planar coefficients, rounds onto a rational grid and restores their exact orbit total. It expands these terms in physical Pauli operators and verifies that the space-group average and even translations give the prescribed physical Hamiltonian coefficient by coefficient.

The new redistribution terms are differences of two lattice-symmetry images of the same local observable. An observable is either a product of triplet projectors, or a dot product of spin sums multiplied by projectors on disjoint spectator dimers. The signed sum cancels exactly when averaged over the translated fragments. Each exchange either contains a complete dimer spin or carries an occupied spectator, so all such terms annihilate the complete local dimer vacuum. The verifier separately tests the physical vacuum columns of every parent. It checks that the support embeds in each admissible periodic box, that a uniform local occupation coefficient $a$ produces $faD$ for $f$ complete dimers, and that each target square receives unit total weight. Constants contribute $N/2$ times the local scalar coefficient.

All local operators commute with global spin rotations. For an even number of spin-half sites every spin multiplet contains magnetization zero. Local passive dimer occupations and signed spin reversal further split that sector. Positivity is tested on the complement of the all-singlet core. Any extra spins may be in an arbitrary state. On the omitted core the parent and all orbit differences vanish, while the scalar lift is nonnegative. The program builds the matrices using integers. It checks selected entries independently using the physical identity $4\mathbf S_a\cdot\mathbf S_b=2\,\mathrm{Swap}_{ab}-I$. Rational Gram proposals are accepted only when the integer residual has a strictly positive diagonal-dominance margin. The floating-point search weights and the eigenvalues used to propose coefficients play no role in this test. [Verifier](overlap_verify.py) · [Gram arithmetic](../problem-98-continuation/compact_gram.py)

At the physical target the same frozen redistribution has a strictly negative local expectation on an explicit integer vector. This rules out simply continuing these coefficients to 0.63. The sign concerns one overlapping local operator. [Local obstruction program](test_extrapolation.py) · [Integer vector](target-local-vector.json.gz)

## Reproduction and status

Keep this directory beside the repository folders `problem-98-mixed` and `problem-98-continuation`. The reference environment used Python 3.12.14, NumPy 2.3.5, SciPy 1.18.1, SymPy 1.14.0 and python-flint 0.9.0. The optional numerical optimizer used Clarabel 0.11.1. The complete bounded-memory replay below covers every numerical inequality in this submission.

### Complete replay of all 76 blocks

From this directory, with the dependencies listed above and at least 4 GB of temporary disk space, run

```sh
OPENBLAS_NUM_THREADS=3 VECLIB_MAXIMUM_THREADS=3 OMP_NUM_THREADS=3 python -B replay_all_blocks.py --report complete-replay.local.json
```

Each certificate is rebuilt from its rational coefficients. The program verifies its parent digest, physical vacuum, finite-volume identities and the SHA-256 digest of every full zero-magnetization sector against the original input manifest. It splits each sector by the signed global spin flip and checks that the dimensions account for every state outside the vacuum. It reloads each signed matrix in a separate process, recomputes its digest and constructs a fresh disk-backed Gram factor. All 76 checks use the exact residual test described below. The inputs for the sign decision are the integer matrix and the newly constructed factor. The program concludes by evaluating the rational bounds from the certified weights. [Complete replay program](replay_all_blocks.py) · [Original sector fingerprints](matrix-fingerprints.json)

- **Stability through 0.612047.** The 20-spin unrestricted certificate covers all 184,754 nonvacuum basis states of the central magnetization sector. Its eight passive-occupation masks give 16 signed blocks, including positive and negative spin-flip parity at order 37,037 for mask 7. Interpolation at $h=0.09$ gives the uniform gap $1471133J/3061695000000$ at the rounded endpoint.
- **Energy at the physical target.** The second 20-spin certificate covers the same 184,754-dimensional space with its own matrices. All 16 blocks give positive exact margins. At $(g,h)=(0.63,0.09)$ this yields $-323/840\le E_0/(NJ)\le-3/8$.
- **Other claims in this submission.** The two square certificates contribute 16 and 8 blocks. The planar certificate contributes 4. The coupled and weak-layer certificates contribute 8 each. These 44 blocks cover the auxiliary inequalities used in the occupation and interlayer results, including stability at $g=0.63$ through $h=0.026022$.

In the JSON, each entry in `certificates[].proofs[]` includes the passive mask, signed parity, sector and parity-matrix SHA-256 digests, block order, original common denominator, grid exponent, positive integer residual margin, and peak RSS in bytes. In the reordered integer block coordinates, $R=2^k A-QQ^T$ and the recorded margin is $\min_i(R_{ii}-\sum_{j\ne i}|R_{ij}|)$. Here $k$ is `grid`. This is a bound in integer matrix coordinates. The physical uniform gap above comes from the rational interpolation. [Full measured report](complete-replay.json) · [Exact tiled Gram test](bounded_gram.py)

The reference run took 764.6 seconds. The largest positivity worker used 1,477.5 MiB peak RSS. The largest reconstruction worker used 1,634.5 MiB. Workers ran serially. Adding the driver peak to the larger worker peak bounds resident memory by 1,831,600,128 bytes (1.71 GiB) for this run. Each factor is deleted before the next block starts. Use `--scratch DIRECTORY` to choose the temporary volume. Peak RSS and the quantized factors can vary with the platform. [Reviewer request](https://github.com/OpenRSI-Foundation/physics-commons/issues/244#issuecomment-7447617160)

### Search and structural checks

The following commands additionally reproduce the search inputs, the quick structural check, the original in-memory implementation and the test of direct extrapolation.

```sh
python -B check_search_inputs.py
python -B reproduce.py
python -B reproduce.py --full
python -B test_extrapolation.py
```

The coefficient check reconstructs the rounded numerical proposals. The ordinary reproduction command rebuilds every integer matrix and compares the complete magnetization-sector fingerprints to the reference. It also checks the physical vacuum, lattice normalization, inputs and archived block reports, and derives the exact rational conclusions. The full reproduction command also recomputes positivity for every large block. Each 20-spin check covers 184,754 central-magnetization configurations outside the kernel, with the largest matrix of order 37,037. Each square certificate and the isolated-layer certificate cover 12,869 configurations. Each 18-spin mixed-layer certificate covers 48,619 configurations. Numerical libraries may propose different valid Gram factors. The physical conclusions are rational and fixed by the supplied inputs.

Direct sums of every individual translated correction were also evaluated on nonuniform physical-spin configurations on the $4\times4\times4$ and $6\times4\times6$ tori. The resulting corrections cancel separately on each torus. The optional `--hybrid-gram` flag on the full reproduction uses split dense and sparse integer products on blocks of order at least 12,000. [Finite-lattice check](finite_boxes.py) · [Split Gram calculation](hybrid_gram.py)

### Memory-bounded replay of the four order-37,037 blocks

Run the following command from this directory with the dependencies above.

```sh
python -B replay_large.py --report large-replay.json
```

The command rebuilds the two 20-spin integer certificates from their coefficients, checks all eight magnetization-sector fingerprints of each against the original manifest, and constructs the signed spin-flip blocks of passive occupation mask 7. The parent sector has 74,074 central-magnetization states. Its spin-flip eigenspaces with eigenvalues +1 and −1 each have 37,037 states. The command recomputes the positivity of all four blocks in separate processes. The remaining blocks are outside this command's scope. The command for every block in all seven certificates is `python -B reproduce.py --full`.

The ordinary `python -B reproduce.py` lists its checks, including the matrix fingerprints, physical vacuum, lattice identities and rational conclusions. Its default report records `positivity_recomputed: false`. Each archived positive margin is inspected. The four-block command constructs fresh factors from the integer matrices, without reading a saved Gram margin or factor. [Default output](check_output.txt) · [Four-block report and full fingerprints](large-block-replay.json)

For each symmetric integer parity matrix $A$, the verifier permutes rows and columns together and constructs a lower-triangular integer matrix $Q$ panel by panel. Cholesky and triangular solves on small panels propose the entries of $Q$. For every entry of $R=2^k A-QQ^T$, the verifier computes the exact integer residual, where the exponent $k$ is the `grid` in the report. For each column panel it accounts for all earlier columns and the current panel. Later columns have zero entries in these rows. Each off-diagonal tile contributes to both sets of row sums. A positive integer margin $m=\min_i(R_{ii}-\sum_{j\ne i}|R_{ij}|)$ proves $2^k A\succeq m I$ in the integer matrix coordinates.

For the Gram products, each dense row part has squared norm strictly below $2^{52}$. Cauchy–Schwarz bounds the sum of absolute products of two dense row parts by the same number, so the binary64 products and sums are exact integers. The remaining sparse terms use signed 64-bit integers. The verifier bounds the full squared row norms from above with integer arithmetic and checks the range of the residual sums. The strict margin, checked against zero, determines acceptance. [Panel verifier](bounded_gram.py) · [Block reconstruction, identifiers and process measurements](replay_large.py)

The reference run used the default tile of 256 rows. Full sectors and individual parity blocks are identified by canonical SHA-256 hashes. For parity blocks the hash covers the mask, signed parity, denominator, dimensions and the canonical integer CSR arrays. The sector hash additionally identifies the parent basis and its ordered states using the original fingerprint convention. The published JSON gives the complete identifiers, four integer margins, and measured peak resident memory in bytes for each process.

An optional small control compares the tiled method against unbounded Python integer arithmetic, reconstructs the disk factor independently, and checks that a matrix with a negative diagonal fails. Run `python -B test_bounded_gram.py`.

On macOS-15.6-arm64-arm-64bit (arm64), the largest PSD worker reached 1,468.4 MiB peak RSS. The largest worker across construction and verification reached 1,584.8 MiB. The driver's peak plus the largest worker peak was 1,719,271,424 bytes (about 1.60 GiB), an upper bound for the serial run. The four-block run took 558 seconds. A factor occupied 2,762,412,964 temporary bytes. Allow 4 GB of temporary disk space. The verifier holds two row-panel prefixes in RAM and stores the triangular factor on disk. `--scratch DIRECTORY` selects the temporary volume.

- **unrestricted**, sector `faeccb00d9ffb7a6a5ee083690436a3721bd0a4b5864d5e8600363b6addd2a3a`. Parity +1 has block `84e892023528188e3ac5cfc0b32ced3c4d0a96ebd27237cedbe0fb26187fe782` and margin 890,409,173,333. Parity −1 has block `630c2e6a935f4be73eed28142742446bfa8220eb215e004b80e98f4f3258ede9` and margin 896,615,398,542. Both margins use $k=17$ in the equation above.
- **target-energy**, sector `dba7421dd6e95218d5a71f3ac1b0cac32c7eb05e1f23094933e1d9ff7b8ffa9d`. Parity +1 has block `96d8cd442d82f6ae11f39d73b91a2b3fcbc6b306f68f44feb0d90c39b183872b` and margin 2,878,403,438,865. Parity −1 has block `761bb5b11341bea6a55bce5d6cf508762185fbf82175fd7680cd965b4d0f2267` and margin 2,872,832,847,842. Both margins use $k=13$ in the equation above.

The optional search program uses Clarabel in addition to the verification dependencies. It generates floating-point candidates from a parent fragment and can resume from a saved proposal. The bounded orbit coefficients used for verification are all included. [Candidate search](search_candidates.py) · [Raw proposals](search-inputs.json.gz)

This supplement is submitted for independent mathematical review. The earlier official benchmark run certified a separate L3 control at $g=0.567661$. Expanding the previous $g=0.6026$ certificate into the checker format exceeded its 8 MiB file limit. The new orbit representation is validated by the public verifier above. No L4 is claimed. [Earlier official control](../problem-98-mixed/check_output.txt) · [Earlier checker size verdict](../problem-98-continuation/official-endpoint.json) · [Redacted execution record](trajectory.jsonl)

Miyahara and Ueda compared magnetic susceptibility for the real material with calculations at $J'/J=0.635$ and $J''/J=0.09$. The benchmark uses $g=0.63$ exactly. Vlaar and Corboz studied its phase diagram with tensor networks. The prior literature search also covered planar cluster estimates and multitriplet excitations. We found no derivation of these two square-occupation bounds in those works. We had previously read the community comparison in issue 95 and its description of conditional terms. Its provenance and the scope of the original benchmark claim are documented with the previous material. [Miyahara and Ueda, Fig. 7](https://www.jps.or.jp/books/jpsjs/69B/jpsj.69sb.072.pdf#page=4) · [Vlaar and Corboz](https://arxiv.org/abs/2302.07894) · [Löw and Müller-Hartmann](https://arxiv.org/abs/cond-mat/0104385) · [Wang and Batista](https://arxiv.org/abs/1802.09428) · [Community comparison](https://github.com/OpenRSI-Foundation/physics-commons/issues/95#issuecomment-7395686942)

Original code and certificate data use the repository Apache-2.0 license. Text is offered under CC BY 4.0.
