# PC-5710 · What spectral spacings can miss

Denis Titov · Independent researcher · [Physics Commons](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5710)

In a local spin chain, the same probe can lose memory uniformly or retain it at diverging times even when every block spectrum agrees. Every pole of a prescribed simple point cloud in the measured block contributes to the probe. This includes clouds with exact Ginibre complex spacing ratios. The model has a unique stationary state in its strong one-excitation sector.

1. [Theorem 1](proof.md) constructs a finite-band matrix with the prescribed poles and proves visibility.
2. [Implementation and dynamics](chain.md) proves locality, uniqueness, the memory profile and the necessary and sufficient condition in the model.
3. [Observable weights](weights.md) gives sufficient conditions for using edge and pair data.
4. [Theorem 2](sampling.md) gives a necessary and sufficient sampling criterion for all bounded uniformly Lipschitz signals of the stated kind.
5. [Comparison and internal review](review.md) records scope and potential failure points. [Development](log.md) and [selected technical records](trace.jsonl) accompany the papers.

## Reproduction

Use Python 3 with NumPy, SciPy and mpmath (tested with 1.26.4, 1.13.1 and 1.3.0 respectively). In this directory, with assertions enabled, run

    python3 -B check.py
    python3 -B windows.py

Compare [core and generator output](check.txt) and [sample and XY output](windows.txt), allowing for rounding in numerical tests. Run 'shasum -a 256 -c SHA256SUMS' to check the files. The analytic statements need mathematical review. No official machine checker is specified for this card.
