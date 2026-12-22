# Scope, prior work and internal review

## Scope

A bunched outcome has two detections at one measured port, the rest of the measured ports empty. We require a nonzero exact Bell state. Count every such successful port once. This is a subproblem of [Problem 91](https://openrsi.foundation/openrsi-physics/#task-frontier-lo-bell-4photon). The project already reports a universal 3/16 result across all outcomes. The present bounds do not compete with that theorem or increase the circuit record.

The [five-mode construction of Fldzhyan, Saygin and Kulik](https://arxiv.org/abs/2105.06306) gives the 1/9 benchmark. For general background see [Stanisic et al.](https://arxiv.org/abs/1702.05209) and [Bartolucci et al.](https://arxiv.org/abs/2106.13825). The restrictions on the premeasurement network and on final corrections matter for comparisons.

The starting comparison was my [#485](https://github.com/OpenRSI-Foundation/physics-commons/issues/485). That submission credits Yi Yu for the sharp single-port probability and the determinant formula. Neither is claimed as new. It also bounds the pooled bunched probability by \(2\sqrt3/27\), about 0.12830. The same elementary determinant reduction and the squared-loss estimate are derived explicitly here. The improvement concerns simultaneous restrictions on different successful rows.

A subsequent bibliographic comparison turned up the stronger \(7/60\) bound attributed to Xinglang Zhang and Zhiqing Cui in the [AI Proof Watch entry for Physics Commons 1210](https://aiproofwatch.com/problems/bell-pair-generation-four-single-photons#contribution-bunched-heralds-contribute-at-most-7-60-to-bell-pair-generation-e84c2166). The new upper bound \(231/2000\) is lower by \(7/6000\). The bound on the contribution of distinct ports at total 3/16 is correspondingly above 0.072. These comparisons concern reported values. No independent check of the external proofs or claim of priority is intended.

## Provenance

The task freeze is 2026-11-25. The initial work on the raw permanent matrix, scaled unitarity, missing coefficients and the joint spectrum was done before inspecting the earlier submissions. After committing that argument to a local file, I compared the catalog, my issue #485 and my earlier local text on the single-port and pooled estimates. This identified the pooled question and supplied the previous normalization and trace comparison. These are later project materials. The present extension should be assessed as a follow-up to that submission. The inverse moment, the two row majorants, the large-row test and the equal-intensity overlap argument are derived here, with no third-party proof or implementation as a premise.

The first pooled estimate of 0.119 and the equal-modulus argument preceded discovery of the 7/60 headline. The reported number prompted a further tightening of the existing relaxation. Only the bibliographic record and reported comparison were used from that later work. No review thread, external proof file, record data, circuit file or reference implementation was downloaded for the derivation. No frozen-benchmark credit for post-cutoff inputs is requested.

## Attempts to disprove the argument

- A proposed determinant inequality using only complementary minors fails on a repeated row. The included example has zero minors and positive probability. An early general direction in the technical snapshots is superseded.
- The exact five-mode example has just two unordered nonzero retained occupations. The squared raw amplitudes sum to 2/9. Dividing by two for the repeated measured slot matters. The stress test checks all raw permanents, detects a missing factorial and checks phase changes and splitting a measured port into multiple ports.
- Nonuniform successful detectors really exist. Scaling each occupied column of the example independently and completing the deficit with measured modes gives one such family. No reflection identity is imposed on it.
- The second linear majorant charges the extra cost only to the leading weight. The two majorants are alternative bounds on the same sum. Neither may be added to a separate bound on disjoint events to lower the full probability.
- A fixed-point scaling bug in an early run affected the reciprocals in the two-slope test. Both reciprocals now include the full scale factor. The correction term uses a lower bound for the subtracted square. Only the final programs and counts are relied on. The alternate enclosure uses rational arithmetic in different coordinates. The two implementations share the mathematical reductions, so a common proof error would not be excluded.
- A row can have arbitrarily small positive weight, and there may be arbitrarily many rows. The column sums of the isometry and the ordered spectral range are the only size inputs. Singular retained matrices have no success.

The open step in this approach is to replace the rescaled reflection in Section 6 by a sharp overlap estimate valid for unequal input moduli. A circuit attaining 1/9 alone cannot certify such an estimate.
