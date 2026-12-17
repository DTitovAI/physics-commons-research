# Supplementary technical log

## Start

The objective is an explicit uniform fidelity loss below 7/9 for nonproduct pure stabilizer Choi terms that do not route one input through a Clifford with a stabilizer condition on the remaining inputs. All original operational assumptions and source controls are unchanged. No external sources, data, or earlier solutions are consulted. The only sources are the sealed original derivation and its data in the enclosing directory. Technical call and output records are retained separately. All times are UTC.

## 2026-12-17T23:03:11Z

Verified the original seal and every listed digest. Created the isolated margin subdirectory and this log.

## 2026-12-17T23:03:29Z

Reviewed the original verifier and phase formula. To certify a rational trial ceiling T the four-direction filter becomes (1+T) w_a <= (1-T)(w_b+w_c). For an Eisenstein entry M=r+s omega the exact best cube-root interference is max(-2r+s,r+s,r-2s). The absolute-value bound can lose this phase information, especially for a product of two singletons. Search for the exact optimum among nonrouting terms, omitting a single active singleton. The product coherence test generalizes to mu <= 2T-1.

## 2026-12-17T23:04:06Z

Created explore.cpp to compute actual phase-optimized maxima on connected components through size eight and retained products. The three-site repetition line has weights 1,64,64 and coherence -27, attaining 91/129. Use this as an initial candidate lower bound on the optimum. Retain component tuples by the coherence threshold 53/129.

## 2026-12-17T23:05:04Z

Created and ran profile.cpp to estimate direction counts at potential lower ceilings and ran explore.cpp. Results are in profile.txt and explore.txt. The largest connected optimum through order eight was 401/522. An active singleton times a connected eight-site component reached 599/774, with tuple (22016,88064,88064,0,-65280). Hence the optimal loss is at most 1/258. Use T=599/774 and attempt to certify the stronger phase-independent inequality (599 w_a + 212(w_b+w_c))^2 >= 774^2 |M|^2. The order-nine filter becomes 1373 w_a <= 175 (w_b+w_c). For components use threshold 212/387.

## 2026-12-17T23:05:26Z

Derived check.cpp from the original verify.cpp with the new threshold, the inclusive filter and an exclusion of only the singleton from individual connected gap tests. Launched the six-thread check. The candidate witness has a simple implementation: constrain the last eight computational labels to x,x,x,x,x+1,x+1,x+1,x+1. Phase the first input by Z to power x-1 and project the logical x on the uniform superposition. The three restricted diagonal weights are 256,65536,256 in scale 9^8. Every off-diagonal vanishes because one coordinate is zero at exactly one of the two distinct labels. This gives probabilities 1/258,128/129,1/258 on the three phase shifts and the candidate fidelity 599/774. A single coherent postselection makes this a pure Choi term.

## 2026-12-17T23:05:43Z

The comparison of verifier versions used a diff command that displayed file timestamps in local format in the two header lines. For a UTC technical export replace those timestamps with marked UTC equivalents from the following file metadata check. Created witness.py and computed the exact selected matrix, success probability, phase mixture and fidelity. See witness.txt.

## 2026-12-17T23:06:16Z

The exact check passed on all connected cases, including 123657260 reduced lines at order nine, on all 67 partitions with at least three active components and on 4570 retained pair tests. Only the pair of orders 1 and 8 gave zero gaps, twice under the two orientations. No negative gaps. This proves the exact loss 1/258 given the witness. Next independently count the modified filter and repeat the check using the original sealed lists.

## 2026-12-17T23:07:21Z

Created the supplementary reproduction script and count.cpp and launched a clean second run. Wrote margin/proof.md with the explicit inequality, component estimates, equality witness and consequence for mixtures.

## 2026-12-17T23:07:46Z

The fresh supplementary reproduction succeeded, with independent center count 247311389 including 3131 zero centers. Checked all documentation references and exact table entries. A separate Python check verified all 67 component partitions and the maximum arithmetic range. Reverified the original 77 sealed files. The original seal is unchanged.

## 2026-12-17T23:08:10Z

Inserted the exact largest cap product for three or more components in the proof, then created the supplementary README, scientific digest manifest and local combined scientific archive. Verified every archived entry against the original and supplementary manifests. The supplementary inventory lists prior files under margin only, and the new seal includes the inventory. Paths in the supplementary manifest and seal are relative to the enclosing isolated directory. The unchanged original seal remains separate.
