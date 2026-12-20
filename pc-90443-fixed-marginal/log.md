# Technical work log for PC-90443

All recorded times are UTC on 2026-12-20. [Technical selection](trace.jsonl) includes retrieval identifiers and file hashes, dated mathematical tests, source revisions and test output. Some exploratory searches and intermediate operations are omitted. Drafts in that record are superseded by the files next to this log.

* 07:21–07:22. Read the public statement and ZZW v2. Extracted the Choi constraints in (79)–(86). The single NS dominator forgets the untouched output constraint.
* 07:24–07:26. Tested a depolarizing isometry with the entire environment available to Alice. A postprocessing carrying a CP identity component must become a replacer by invertibility. Combined the two directional residual marginals by attaching missing output states. For nonzero error added a small fraction of the normalized NS dominator. Checked the full diamond radius in GJL Theorem 11 and F1–F3. The proof uses their family result, not an equipartition assumption for fixed channel pairs.
* 07:29. Constructed the two-copy erasure rows with common mass three. A fully classical A record would allow input-dependent correction on erasures. Retained the coherent A marginal and dephased B only. Tested a flagged classical direction for ordinary relative entropy, with a measured single-use lower bound of log2(3/2) and limiting cost 1/2.
* 07:31–07:35. Wrote the derivation, clarified the erasure example and reconstructed (86) by dephasing before averaging. Ran the test below. Changing only the singleton flip weights keeps the row sums but violates the NS equality. The corrected rows give equal laws on all four inputs. Exact PSD tests passed at three smoothing weights.

~~~sh
python3 -B check.py
~~~

[Output](checks.txt). No test by itself certifies an asymptotic equality. See [scope](review.md) for the dependencies.
