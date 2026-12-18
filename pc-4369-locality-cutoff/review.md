# Comparison and internal review

## Target and prior work

[Gallego, Wurflinger, Chaves, Acin and Navascues](https://arxiv.org/abs/1308.0477) formulate the operational definition (Definition 4) and the converse (Open Problem 1). Their Theorem 4 proves equality in a $(1,2)$ scenario with binary inputs and outputs at every step. Our smallest alphabet also has $(1,2)$ steps and binary outputs but has four choices for Alice and for Bob's first setting. The alphabet distinction is essential. Their Theorem 5 concerns the gap between postselection and operational locality. Passing postselection alone would not suffice here.

[Gallego, Wurflinger, Acin and Navascues](https://arxiv.org/abs/1112.2647) provide operational background on allowed processing of correlations. We use the bipartite sequential definition of the first reference. Hall's marriage theorem in its fractional form follows here directly from the standard finite max-flow/min-cut theorem.

The [earlier work on a common law for measurement trees](https://github.com/OpenRSI-Foundation/physics-commons/issues/2324) motivated the use of a common prior and a residual measure. The [Alice-side Bell tests](https://github.com/OpenRSI-Foundation/physics-commons/issues/2859) motivated keeping the same deterministic tables across experiments. Neither theorem is assumed. The companion PC-4370 analysis shares the example and both finite-budget simulation arguments, which are included in both manuscripts for readability. Its separate claim is an entropic obstruction with a matching quantum rate. Here the distinct contributions include an exact noisy classical benchmark and the unbounded-copy restricted protocols.

A search on operational locality, time-ordered models, sequential wirings and both open problems did not identify this copy bound in the sources examined. No priority claim follows from that search.

## Attempts to break the construction

* A preselected first flag can have probability arbitrarily small. For a fixed record of that flag the selected word is already fixed, so the continuation has an explicit local table. Postselecting after a Bell input would be outside the question.
* Holding the first word fixed across all paths is unnecessary. The silent word in the donor cell and the actual recipient word may differ. Excluding either one word removes at most $q$ before conditioning. The construction uses this worst case.
* The density calculation would overcount sign branches if it paid for all of them at each table. The unique-leaf argument fixes flag **identities**, with order and choices recomputed along that path.
* Testing just one Alice output at a time could miss inter-copy correlations. The exact checks use every setting product moment, including all subsets of copies, with three scheduling policies for each of one to three copies. The three-copy tests include adaptive queries after all flags and feedback into new calls.
* There are 4,096 exact two-copy cut checks including all choices of half factors, then 256 cuts and 27 path checks in a three-copy feedback example. The deliberately bad frozen-mask coupling has the correct flag probability but fails the unused-output test.
* The exact single-copy threshold $1/2$ applies to the restricted class at unit visibility. We do not claim the sufficiency threshold $2^{-m}$ is necessary for general bounded menus. Across unrestricted trees, increasing $N$ sends the fixed-alphabet example back to the time-ordered threshold.

[Finite checks](checks.txt) and [rational lemmas](Bounds.lean) do not formally verify the general argument.
