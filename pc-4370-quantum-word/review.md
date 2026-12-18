# Comparison and internal review

## Target and prior work

[Gallego, Wurflinger, Chaves, Acin and Navascues](https://arxiv.org/abs/1308.0477) ask in Open Problem 3 whether the operational quantum test suffices for a common sequential model. This work excludes any fixed finite cutoff even for a fixed alphabet. The behavior varies with the cutoff.

[Bowles, Baccari and Salavrakos](https://quantum-journal.org/papers/q-2020-10-19-344/pdf/) give a sequential operator characterization and a hierarchy of relaxations. The hierarchy in Section 3.1 concerns constraints on sequential operators. Our bound uses the common state before the second query and is compared directly against multi-copy ordinary tests. The number of copies is distinct from a relaxation level. No identification of commuting-operator and tensor-product models is used.

[Nayak](https://arxiv.org/abs/quant-ph/9904093) gives the entropy method for accessing encoded bits. [Kaniewski, Tomamichel and Wehner](https://arxiv.org/abs/1402.5722) develop entropic bounds involving effective anticommutators. We use standard quantum relative entropy, data processing, strong subadditivity and operator monotonicity of log. Here the measured spectral statistic for each index concerns the two *alternative Alice settings*, while the bit being inferred is Bob's first input after success. The domination by the initial marginal charges the success cost even if the accepted words are biased. The matching Hamming ball with local qubit measurements is specific to the score in the proof.

The family and the two finite-copy local constructions are shared with our companion PC-4369 analysis. That note also treats classical thresholds and restricted feedback. Both include the common arguments so they can be evaluated separately. We build on the common-prior idea of [PC-281](https://github.com/OpenRSI-Foundation/physics-commons/issues/2324) and the common Alice constraints of [PC-9857](https://github.com/OpenRSI-Foundation/physics-commons/issues/2859). The distinct contribution here is the success exponent, the quantitative separation and the exclusion of even limiting sequential quantum realizations.

A limited search for OpQuant, time-ordered correlations, sequential Bell tests, entropy and effective anticommutators did not identify this rate and copy comparison. A literature review is requested.

## Attempts to break the argument

* A first measurement can disturb Bob's system. All its continuations still give decompositions of the same steered state on Alice. The proof never chooses simultaneous second outcomes.
* The spectral operators on Alice need not commute. Each comparison uses a separate measurement on the same conditional ensemble. In (2) an operator order bound on the signed state difference is tested on the two positive parts separately.
* Selection can correlate the input bits. In the example retaining only the two equal-bit words, the joint entropy is one bit and the sum of marginal entropies is two. The converse uses the inequality in this direction and keeps the relative entropy cost of selection.
* At visibility one the threshold is $2^{-k}$. At visibility $1/\sqrt2$ acceptance is certain. At intermediate visibility the matching rate does not assert a finite-length formula. The exact qubit checks include both endpoints and nonsaturating shells.
* The numerical tests use exact rational coefficients before a common normalization for 3,648 setting tuples. A grid for the entropy and Cauchy steps is diagnostic. Integer checks also verify the constants for the distance estimate and the size of Hamming balls through $k=1024$ on the displayed subsequence. The latter counts are bounds from the argument, not simulations on that many copies.
* The finite-copy limit has a sequential realization at its endpoint. No compactness argument here supplies one counterexample passing all possible tests.

[Finite diagnostics](checks.txt) and [auxiliary lemmas](Bounds.lean) do not formally verify the general proof.
