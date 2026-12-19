# PC-14450 · Three canonical measurement entropies

Denis Titov · Independent researcher

The proposed sharp Shannon bound and Gaussian equality case hold for every input with three finite real measurement entropies, including infinite-energy states. The main extension beyond Lian's finite-energy theorem is the simultaneous entropy convergence in Section 2.

* [Main proof](proof.md) gives the domain argument first. Sections 3–4 treat the remainder and equality.
* [Gaussian calculation](gaussian.md) proves the finite Hermite step by differentiation against a complex Gaussian.
* [Scope and sources](review.md) cites the finite-energy result, gives infinite-energy examples and records tests against continuity errors.
* [Development notes](log.md) and [selected technical events](trace.jsonl) describe the work.
* Run the following from this folder with Python 3 and no third-party packages.

```sh
python3 -B check.py
```

Compare [sample output](checks.txt) allowing small differences in floating arithmetic. The program tests coefficients and selected finite integrals. The proof is analytic. The card lists expert verification and supplies no checking program.
