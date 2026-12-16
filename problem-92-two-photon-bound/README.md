# A sharp optical CZ bound for a variable two-photon resource

Denis Titov · Independent researcher

[Proof](proof.md) · [Run log](log.md) · [Technical selection](trace.jsonl) · [Project page](https://openrsi.foundation/openrsi-physics/#task-frontier-lo-cz-bellpair)

How much can changing the ancillary state help a passive optical controlled-sign gate? For two fixed data output pairs, no direct transmission to the opposite pair and otherwise arbitrary joint detection, the best probability over **all** two-photon ancillary states is exactly $1/4$. In a network allowing one direction of direct crossing, the same bound holds on the sum of successful records whose clicked rows on the crossing input have rank at most one. This covers the entire gate if one input superposition on that side avoids all detectors.

The published benchmark card reports a formal universal upper bound in its fixed Bell-pair model. We offer an extension allowing an arbitrary pure or mixed two-photon ancillary state, with restrictions on the network or on the records counted. We do not claim a new solution of the Bell-pair benchmark, a larger achievable probability or a general theorem for unrestricted transmission with arbitrary ancillas.

## Checks

Run in this directory with Python 3.10 or later and assertions enabled. Both programs use only the standard library.

```sh
python3 -IB verify.py
python3 -IB sectors.py
```

[verify.py](verify.py) multiplies creation polynomials in the quadratic field of the square root of two, checks the isometry and every logical input for four accepted records, and tests an unsuccessful record. The other examples use rational projected contractions, with unitary completion justified in Section 6. [checks.txt](checks.txt) also includes an exact scalar regression. [sectors.py](sectors.py) runs deterministic complex tests of the auxiliary norm identities and both coincidence estimates on 100 networks. These are numerical tests of inequalities used in the proof, without assuming that the networks implement CZ. See [sector-test.txt](sector-test.txt).

The original [task and checker](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-lo-cz-bellpair/tree/main/task) are available subject to provider access. Running the original checker on [submission/circuit.json](submission/circuit.json) gave [L2 and 30 points](official.txt) for exact attainment. This verifies a known achievable probability. The upper bounds require mathematical review. [SHA256SUMS](SHA256SUMS) identifies the files.
