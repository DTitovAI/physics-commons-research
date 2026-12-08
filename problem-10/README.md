# Minimum edge counts and all minimizers for six holographic entropy rays

How small can a network be if every terminal cut has a prescribed value? For the six labelled rays of OpenPhysics-Bench Problem 10, I obtain exact minima and a finite classification. The graphs may have arbitrarily many internal vertices and arbitrary positive real edge weights. Overall rescaling is immaterial.

For the three main cases the minimum edge counts are **18 for 110, 21 for 145 and 25 for 168**. At each minimum there are exactly two realizations up to renaming internal vertices with terminal labels held fixed. Each pair is exchanged by a symmetry of the corresponding target. For ray 145, for example, exchanging D and O maps one class to the other. Both have seven internal vertices of degree four, fourteen unit edges and seven edges of weight two at the target normalization.

For 146, 180 and 181 the minimum counts are **18, 19 and 21**. The corresponding numbers of classes with terminals fixed are 3, 10 and 3. Modulo the symmetries of the target including the purifier, they are 3, 7 and 3.

[The local run of the official checker](check_output.txt) returned valid, level A, milestone L4 on all six [graph witnesses](submission/graphs.json). It checks graph realizations and their sizes. The claims about lower bounds and exhaustiveness rely on the [separate proof](proof.md), 982 exact linear combinations of cut inequalities, and a finite equality-case enumeration. They are submitted for mathematical scrutiny. No expert endorsement, official leaderboard run or priority claim is implied.

## Replay

Python 3.10 or later is sufficient for the proof. Run these commands from this directory.

```sh
python3 -B verify.py
python3 -B classify.py --export /tmp/rebuilt-minimizers.json
cmp minimizers.json /tmp/rebuilt-minimizers.json
```

The first script computes all cut values from the six witnesses, then proves edge minimality for those functions using integers alone. The second one independently reruns those cap and price checks and enumerates equality cases. [All 22 representatives](minimizers.json) have also been run individually through the project's checker. See [verification](verification.txt), [class counts](classification.txt), [discovery and replay instructions](report.md), [work log](log.md) and [selected technical record](trace/README.md).

## Sources

- [OpenPhysics-Bench, Problem 10](https://openrsi.foundation/openrsi-physics/#task-rep-p3-holographic-6party-v2) and the [official input, rules and checker](https://huggingface.co/datasets/OpenPhysics-Bench/openphysics-bench/tree/main/tasks/rep-p3-holographic-6party-v2). The public page supplies comparison metadata. The independent search uses the supplied target values. No benchmark files are redistributed.
- [He, Hubeny and Rota, arXiv:2412.15364](https://arxiv.org/abs/2412.15364) and [He, Lee and Ooguri, arXiv:2601.19979](https://arxiv.org/abs/2601.19979) for the classification context and the earlier search problem. I consulted the abstracts for context. No published graph for any of the three restricted targets was used.

Denis Titov · Independent researcher · AI-assisted research using OpenAI Codex (GPT-6). Code under the [repository license](../LICENSE-APACHE-2.0.txt).
