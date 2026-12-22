# Problem 82 · Locality at 66% for one common latitude up to 1411/1889 on one side and unrestricted binary measurements on the other

**Partial result.** [Task](https://openrsi.foundation/openrsi-physics/#task-frontier-eberhard-qubit) · [Proof](proof.md) · [Checks and scope](review.md) · [Development](log.md)

Let $k$ be the common absolute component of Alice's nondegenerate effect axes along an eigenaxis of her reduced qubit state. The full ternary distribution is local for every two-qubit state if $k\le1411/1889$ at $\eta=33/50$, or $k\le5/7$ at $\eta=2/3$. Bob's binary POVMs and the number of settings are unrestricted. The proof also gives a state-dependent test beyond these cutoffs and allows Bob's system to have any finite dimension. A common population supplies the azimuth-dependent term. Bob allocates its unused part across all three outcomes, leaving a residual that can be sampled with a fixed Alice answer. The unrestricted problem with varying inclinations remains open here.

The separate two-setting calibration has threshold $8000002/12000001>2/3$. Its settings do not have a common latitude. It gives L2, score 0, with a negative gap at 33/50. The theorem is an analytic exclusion and the checker evaluates only the supplied calibration.

## Reproduction

Use Python 3 from this directory. The two local checks use only the standard library. Run the third command with the distributed checker in its original task directory structure, replacing the relative checker path as appropriate.

```sh
python3 -I -B verify.py
python3 -I -B independent.py
python3 -I -B path/to/tests/check.py submission
```

See [verified.txt](verified.txt), [independent.txt](independent.txt) and [check_output.txt](check_output.txt). Execution times may vary. [SHA256SUMS](SHA256SUMS) records the file hashes. The selected technical history in [trace.jsonl](trace.jsonl) contains exploratory notes and outputs, with UTC file modification times. It is incomplete. Earlier sketches are superseded by the proof and private information is excluded.

## Sources

[Gisin and Gisin](https://arxiv.org/abs/quant-ph/9905018) · [Eberhard, bibliographic record](https://pubmed.ncbi.nlm.nih.gov/9909100/) · [Larsson and Semitecolos](https://arxiv.org/abs/quant-ph/0006022)

Scientific source cutoff 2026-11-25. Earlier issue metadata were seen during screening. The scope of #5158 was compared after deriving the latitude allocation. A search also surfaced a later lossy-singlet title. No later result enters the derivation, and no published answer files or author code were downloaded.
