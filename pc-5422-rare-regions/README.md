# PC-5422 · Rare modes in tetrahedral photonic networks

Denis Titov · Independent researcher

**Partial result.** The [question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5422) asks about two growing networks. I obtain gap closure in probability for a specified equilibrium control, a sharp stability threshold for one rare-region mechanism, and an exact test for the optimized sequence under a compactness condition. Persistence for the actual optimized ensemble remains open.

## What follows

1. [control.md](control.md) proves absence of any limiting complete gap for canonical hard-sphere seeds at fixed positive density below the close-packing density, with Delaunay tetrahedron centroids joined across faces and rods of fixed thickness. With high probability a material-free ball grows at least as $(\log L)^{1/3}$. This implies a spectral distance of order at most $(\log L)^{-1/3}$ at every fixed positive frequency **for every Bloch phase**. The proof keeps the exact seed count, controls long intruding rods, and permits normalization to a fixed network vertex density. It does not cover arbitrary compression, quenching, saturation, or post-processing. A matching filling fraction must be typical for the selected control parameters.
2. [stealth.md](stealth.md) bounds the largest air radius at fixed vertex density by $O(K^{-1}+(N\tau)^{1/6})$ for a per-mode structure factor tolerance $\tau$ below a fixed angular cutoff $K$. Exact stealth implies radius at most $2\pi/K$. For $1/N\ll\tau\ll N$ the growing term is attained up to constants within a relaxed network class, preserving connectivity, degree four, bounded rod lengths and the limiting filling fraction. Mean local energy can be preserved in the limit. This is a sharp scale for creating holes under that tolerance, **not a threshold for gap opening**.
3. [maxwell.md](maxwell.md) proves the spectral witness and identifies the lower limiting all-phase spectral distance with the infimum over all local translated limits, when translates are locally precompact in $L^1$. The approach uses my [PC-380 patch bound](https://github.com/OpenRSI-Foundation/physics-commons/issues/1855) and the local-wave perspective of [the earlier PC-380 result](https://github.com/OpenRSI-Foundation/physics-commons/issues/142). The limiting argument, fixed-count geometry and tolerance construction address additional questions.

## Relation to the sample

[Siedentop et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC11424690/) use annealed continuous random networks and low-mode suppression. Their Figures 2 and 3 describe a thousand vertices, $L=10a$, radius $0.3a$ in the band calculation, and a finite gap of about 0.6% around $f=0.34c/a$ for index 2.1. The control in Figure 1 uses glassy Monte Carlo data. The centroid construction follows [Liew et al.](https://www.eng.yale.edu/caolab/papers/PRA11c.pdf), with the sampling law specified here. We do not assume the Siedentop glass is the uniform equilibrium measure. [Aguilar Uribe et al.](https://arxiv.org/abs/2609.00432) study different amorphous gyroid structures. [Steinegger et al.](https://arxiv.org/abs/2607.13199) discuss the thermodynamic problem. Results for those structures do not settle this particular optimization sequence.

For illustration set $a=c=1$, $w=2\pi f$ and take the reported rounded width literally. The vacuum witness alone would need a radius greater than 400.24 to force a mode strictly inside the centered interval. The conservative Lipschitz mesh error bound alone would first fall below the half-width at 85 points per axis in the side-ten cell. These are sufficient scales for those estimates, not necessary sample sizes or evidence of a numerical error.

[samples.py](samples.py) checks the four meshes in the [published supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC11424690.1/pgae383_supplementary_data.zip). The signed-volume fractions of the 100-unit boxes are 0.34866994 for the stealthy file and 0.29347493 for the amorphous file. The paper states 32% and 31% for the corresponding models. The meshes have paired opposite edges. For the stealthy file the end-cap areas normal to the first axis are about 2909.52 and 3010.80 in squared file units. Naively tiling this crop would introduce face mismatches. These figures describe the stored triangle meshes. I cannot identify them as the seamless coefficients of the Bloch calculation, and infer no inconsistency in the published band calculation. I have not recomputed its bands.

## Verification and next test

```sh
python3 -B check.py
python3 -B stress.py
python3 -B samples.py path-to-pgae383_supplementary_data.zip
lake env lean Bounds.lean
shasum -a 256 -c SHA256SUMS
```

The first two checks are standard-library Python. The optional third requires NumPy and the separately obtained ZIP with the hash in the script. It reads the arrays directly without extracting files. Outputs are in [checks.txt](checks.txt), [sample-checks.txt](sample-checks.txt) and [lean-report.txt](lean-report.txt). Lean 4.35.0 with Mathlib verifies auxiliary inequalities only. See [log.md](log.md) for scope.

To establish persistence one needs a uniform residual lower bound on the optimized patch family or an equivalent argument. A useful next input would be actual wrapped coordinates and bonds across sizes, constraints used in relaxation, and a specification of which rare configurations remain admissible. A failure at a fixed positive frequency would follow from a sequence of admissible patches carrying normalized trials of vanishing residual. Neither selected finite prints nor a vertex covering bound determines that conclusion.
