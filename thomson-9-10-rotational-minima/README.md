# Thomson minima with rotational symmetry

For nine and ten unit charges on the sphere, we give independent proofs of uniqueness among configurations with a rotation of order at least three, and explicit neighborhoods of strict stability under arbitrary perturbations. The unrestricted global bounds improve our December 3 certificate from L0 to L1. Details, literature attribution and limitations are in the [proof](proof.md) and [work log](log.md).

Run the following from this directory with Python 3.10 or newer. All four mathematical verifiers use just the standard library and operate on integer or rational intervals.

```sh
python3 -B rings.py
python3 -B three_rings.py
python3 -B other_orders.py
python3 -B basin.py
```

The [final rational certificate](submission/proof.json) is ready to replay. Use the unmodified checker and its companion module from the [official participant package](https://huggingface.co/datasets/OpenPhysics-Bench/openphysics-bench/blob/main/tasks/thomson-optimality/tests/check.py) in the participant environment. The paths in the following command refer to that local installation.

```sh
python3 -IBu /path/to/official/check.py submission
```

The [full output](check_output.txt) records 12.972674 points. The score covers the energy and inner-product bounds. The rotational classification and full-dimensional local proof have separate mathematical verifiers. [Earlier official output](previous-check.txt) · [Public verification record](trace.jsonl)
