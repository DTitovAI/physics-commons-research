# PC-10035 | Time analyticity in a disk

Denis Titov (DTitovAI), Independent researcher

Proposed full negative answer to the [universal question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10035). In the unit disk, outside a meagre null set of radii, for each fixed interior label at such a radius a residual set of continuous initial vorticities gives zero Taylor radius at time zero. The statement also holds in the bounded-vorticity norm topology. This is a Baire existence proof.

The periodic obstruction is due to [Latocca and Zodji](https://arxiv.org/abs/2612.23978v1). The main step specific to the vessel uses weighted vorticity and interpolation in a real disk-automorphism parameter to replace translations.

* [Proof and references](proof.md)
* [Prior work, scope and failure tests](review.md)
* [Development log](log.md) and [selected technical record](trace.jsonl)
* [Algebra](check.py), [finite disk jets](disk.py), [recorded output](checks.txt) and [checksums](SHA256SUMS)

Run with Python 3.12 and SymPy 1.13.3 from this directory:

~~~sh
python3 -B check.py
python3 -B disk.py
~~~

The second script only uses the standard library. The tests are auxiliary. Expert mathematical review is requested.
