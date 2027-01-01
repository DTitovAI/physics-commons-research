# PC-91692 · Joint limit of two ASEP convoy sizes conditioned on adjacent tags in diffusive speed windows

Denis Titov · [Proof](proof.md) · [Check](check.py) · [Output](check.txt) · [Log](log.md) · [Technical selection](trace.jsonl)

Section 1 constructs the joint Laplace transform. Section 2 identifies the queue inputs. Sections 3–5 count adjacent occurrences before conditioning, identify the microscopic constant and prove the weighted limit for a finite partition. Section 6 removes the partition to count only exact coincidences.

## Reproduction

Run `python3 -B check.py` in this directory with Python 3.9 or later and compare stdout with [check.txt](check.txt). The standard-library tests compare ordered paths to binomial determinants, check queue transitions and verify finite killed-chain and marked-stock identities. The exploratory C++ simulation in the technical selection is optional. It plays no part in the proof.

## Scope and provenance

This answers the two shrinking windows in PC-91692. The proof does not condition on two fixed distinct speed values or take an endpoint limit in $q$. It gives a joint transform without assuming independent or folded-normal marginals. The finite checks cover component identities. Sections 3–6 supply the limiting arguments.

[Xiaotian Li, problem proposal #15980](https://github.com/OpenRSI-Foundation/physics-commons/issues/15980) · [Martin, Theorems 1.5 and 3.2](https://arxiv.org/abs/1810.10650v3) · [Amir, Angel, Valkó](https://arxiv.org/abs/0811.3706) · [Aggarwal et al.](https://arxiv.org/abs/2204.05395) · [Tian](https://arxiv.org/abs/2512.19897v1) · [Shmalo](https://doi.org/10.5281/zenodo.25646691) · [Busani et al.](https://arxiv.org/abs/2211.04651)

This folder contains the proposed answer and supporting files. [SHA256 checksums](SHA256SUMS) cover all the other files. Text and data are available under CC BY 4.0 and code under Apache-2.0.
