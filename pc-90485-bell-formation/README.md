# Weyl–Bell mixtures in every dimension d ≥ 3

[PC-90485](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90485) asks for the single-copy entanglement of formation. The [proof](proof.md) gives an exact convergent formula, a global lower certificate at each precision, a limit selecting an optimal ensemble and an analytic classification of every two-label edge. The number of dictionary entries can grow as $(1+M^2)^{d^2}$. Use small supports and coarse grids first.

### Evaluation

Python 3.9 or later, standard library only. Keep assertions enabled. From this directory try

    python3 -B evaluate.py 3 2 0,0,1/2 0,1,1/3 1,0,1/6
    python3 -B evaluate.py 3 16 0,0,19/20 0,1,1/20

The first arguments are dimension and mesh size. Each remaining entry gives the two Weyl indices and a positive rational population in that order, separated by commas. Omit zero populations. The sum must be one. [The evaluator](evaluate.py) imports exact linear system utilities from [check.py](check.py), so keep both together. It gives a rational interval, support-face dual prices and the price shift, and a feasible seed list. Extend prices to missing labels as in Section 3 before shifting. To reconstruct a row with indices $j_i,\ell_i$, normalize its coefficients $j_i^2\exp(2\pi\mathrm i\ell_i/M)$, then twirl with its listed weight. The exact optimal ensemble selection in Section 4 is a mathematical limit. The program implements finite value bounds and feasible LP ensembles.

Run **python3 -B check.py** for the [saved tests](checks.txt). The four-level test uses a different admissible cost rounding. A coarse interval can include zero even for an entangled input. Refine the grid to reduce the rigorous absolute error. The bound is uniform in the populations.

[Scope and comparison](review.md) · [Work log](log.md) · [Selected technical record](trace.jsonl) · [Hashes](SHA256SUMS)

### Additional precision theorem

The main additional result relative to [issue 4288](https://github.com/OpenRSI-Foundation/physics-commons/issues/4288) is in [precision.md](precision.md). It contains a separate algorithm for both the roof and the optional pure phase minimum. Run **python3 -B precision.py** for the [scalar and three-label tests](precision.txt). The script checks the one-sided rational approximation against independent enclosures, then checks determinants and purities of qutrit marginals. It does not implement real quantifier elimination. The earlier LP evaluator has different scaling.
