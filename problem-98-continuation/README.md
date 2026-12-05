# Dimer stability in the three-dimensional orthogonal-dimer stack

Denis Titov, independent researcher · Physics Commons Frontier Problem 98 · 5 December 2026

At interlayer coupling **0.09**, the dimer singlet product is the unique ground state on every periodic box with even sides of at least four, for every planar coupling from zero to **0.6026**. The energy is −3/8 per spin. The proof covers arbitrary states and gives a positive spectral gap uniform in the box size. A linear operator bound extends ground-state stability to the exact fraction recorded in the linked result (approximately 0.6026071941). The previous supplement reached 0.59665. [Tagged result and exact fraction](result-summary.json) · [Exact local coefficients](cell-6026.json) · [Integer verification](proof-6026.json) · [Gap](gap-6026.json)

**At the requested coupling 0.63**, the true ground-state energy per spin lies between **−47/120 and −3/8**. Thus a competing state could beat the dimer energy by at most **1/60 per spin**. The lower bound applies to every state in every allowed box. Equality at the dimer energy remains open. A second cell with 19 spins proves the lower estimate independently of the first endpoint. [Energy proof and normalization](energy-proof.md) · [Target-cell coefficients](cell-energy-63.json) · [Target verdict](floor-63.json)

Two further constraints apply at the same target couplings.

* When the possible total triplet counts contain no run of four consecutive integers and the expected count tends to infinity, the lower limit of energy excess per triplet exceeds 0.0066. The result permits unbounded connected clusters and arbitrarily low density. [Proof of the three-sector bound](three-sectors.md) · [Parity interpolation and local phase noise](parity.md)
* Any state strictly below the dimer energy must have occupation-weighted mean planar triangle negativity above 191/1512 when the vertical period is at least six. At period four the threshold is 47/378. Both bounds allow arbitrary vertical entanglement. [Definition and proof](planar-entanglement.md) · [Five-site integer check](vertical-verdict.json)

## Reproduction

Use Python with NumPy, SciPy, SymPy and python-flint. The reference versions were Python 3.12.14, NumPy 2.3.5, SciPy 1.18.1, SymPy 1.14.0 and python-flint 0.9.0. Keep this directory next to the repository's earlier `problem-98-mixed` directory, which supplies the physical bond expansion and basis transformations. Run from this directory with assertions enabled.

```sh
python -B reproduce.py
python -B reproduce.py --full
```

The first command rebuilds the frozen unrestricted cell from the search weights, checks every coefficient in the translated Hamiltonians and tests the vacuum columns directly in the physical spin basis. It verifies 270 additional integer matrix entries in each cell, evaluates the analytic bounds, and reruns all 251 five-site principal minors. It uses the stored positivity reports for the two large cells. The second command also reconstructs all the large matrices and verifies their positivity afresh, with peak memory dominated by a dense matrix of order 37,037. [Independent physical checks](direct-checks.json) · [Reproduction program](reproduce.py)

## Construction and checking status

The 20-spin cell contains nine complete dimers and two additional spins. Completing a boundary dimer closes a four-link circuit in a plane while retaining exchanges with the adjacent layer. Conditional exchanges, symmetrized products of overlapping bonds and symmetry-related one-triplet transfers redistribute energy between translated cells. The redistribution cancels exactly when summed. The verifier covers 184,754 central-magnetization configurations outside the vacuum in 16 blocks. Global spin rotations cover the other magnetizations. For both energy bounds, rounded Cholesky factors only propose rational Gram matrices. Integer residuals and strict row diagonal dominance decide positivity. Different valid factors can give slightly different certified positive margins. [Local-to-lattice proof](../problem-98-mixed/proof.md) · [Sector construction](verify_sectors.py) · [Integer Gram verifier](compact_gram.py)

A fixed-cell obstruction localizes a limitation of this construction. If only its planar bond coefficients are rescaled, the explicit integer trial vector crosses zero at approximately 0.6029518234 and has strictly negative local energy above the exact rational crossing. Other local decompositions and the full physical Hamiltonian are unrestricted by this witness. [Rational obstruction](rescaling-verdict.json) · [Trial vector](rescaling-witness.json.gz) · [Verifier](rescale_test.py)

The unchanged official checker declined the 13,480,601-byte expanded endpoint file at its 8 MiB input limit. The independent exact checks above establish the stated bounds for mathematical review. The earlier official control returns L3 at 0.567661. The original accepted partial result has a separate scope. [Original checker output for this endpoint](official-endpoint.json) · [Earlier control](../problem-98-mixed/check_output.txt) · [Commons issue 239](https://github.com/OpenRSI-Foundation/physics-commons/issues/239)

Reading Fig. 4 of Vlaar and Corboz, the point at planar exchange 0.63 and vertical exchange 0.09 lies on the dimer side of their numerical phase boundary. This is supporting physical context. For comparison, another Commons contributor reported 0.5958018. Relevant antecedents include numerical phase diagrams for the stacked model, cluster bounds in two dimensions, and the spin-one–spin-half entanglement criterion. The public comparison predates this continuation and helped motivate conditional exchanges. We make no frozen-benchmark rediscovery claim for the shared idea. [Comparison in issue 95](https://github.com/OpenRSI-Foundation/physics-commons/issues/95#issuecomment-7395686942) · [Vlaar and Corboz](https://arxiv.org/abs/2302.07894) · [Löw and Müller-Hartmann](https://arxiv.org/abs/cond-mat/0104385) · [Chen and Büttner](https://arxiv.org/abs/cond-mat/0201003) · [Schliemann](https://arxiv.org/abs/quant-ph/0212114) · [Redacted execution record](trajectory.jsonl)

Original code and certificate data use the repository Apache-2.0 license. Text is offered under CC BY 4.0.
