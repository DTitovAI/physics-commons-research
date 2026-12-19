# PC-15509 · Common gaps without stealthy vertices
Denis Titov · Independent researcher

Proposed full negative answer to the necessity question as formulated for general disk-and-wall networks. The example has bounded holes, large finite contrast and degree-two vertices. It leaves open necessity for more restrictive network classes.

* [Uniform whole-plane exclusion](proof.md)
* [Random law, vertex fluctuations, dielectric spectrum and density of states](law.md)
* [Comparison, limitations and checks](review.md)
* [Development log](log.md) and [selected records](trace.jsonl)

For auxiliary checks run **python3 -B check.py** from this directory using Python 3.9 or newer, with assertions enabled. Only the standard library is required. Compare with [checks.txt](checks.txt). The script checks arithmetic, form cancellation and variance identities. It is not a spectral simulation or a formal proof. [Checksums](SHA256SUMS) cover the folder except for the checksum file itself.
