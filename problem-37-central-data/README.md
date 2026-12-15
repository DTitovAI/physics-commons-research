# Identifying the law of an elastic star from central observations

**Partial contribution to [Problem 37](https://openrsi.foundation/openrsi-physics/#task-elastic-star-compactness).** We study what exact central data determine about candidate materials in the normalized symmetric degree-six class. The compactness of the certified example is below reported numerical trials. The claim is mathematical identification and feasibility.

1. [Sharp data orders](central-data.md). In the variable $x=r^2$ the coefficients through order 10 of density and radial pressure, or through order 11 of both pressures, suffice at this example and generically under the hypotheses stated there. One scalar multiplying the discriminant remains. A dimension argument shows the orders cannot generally be reduced, even locally on a physical open family.
2. [Example, full-profile proof and sound speeds](proof.md). A four-term polynomial has compactness between 0.39003570219 and 0.39003570221 with radial stability. We determine the complete interval of the remaining parameter consistent with the specified squared speeds on this star.
3. [Sources and related submissions](sources.md). The invariance of a whole spherical slice under a discriminant shift was already stated in #778. This work addresses recovering the law from a finite jet of one equilibrium.
4. [Development log](log.md), [technical selection](actions.jsonl) and [file replay](replay.py).

## Reproduction

Use Python 3.12 with python-flint 0.8.0 for the interval checks. Keep assertions enabled. From this directory run

~~~sh
python3 -IB replay.py
python3 -IB rank.py
python3 -IB pressure_rank.py
python3 -B verify.py
python3 -B pressure_interval.py
~~~

The first two rank calculations use standard Python only. Compare [density minor](rank.txt), [pressure minor](pressure_rank.txt), [continuous enclosure](enclosure.txt) and [pressure interval calculation](pressure_interval.txt). A separate local run of the [OpenPhysics-Bench program](https://huggingface.co/datasets/OpenPhysics-Bench/openphysics-bench/tree/main/tasks/elastic-star-compactness) on [the input](submission/star.json) gave [this numerical verdict](check_output.txt). It measures compactness at two resolutions with an allowance. It does not check the inverse result or the continuum certificate.
