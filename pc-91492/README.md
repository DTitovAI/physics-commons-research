# PC-91492 · A two-site instability at fixed size

Denis Titov · proposed full solution

For each fixed size and parameter in the question, **every** optimizer strictly beating the uniform mean has an exactly zero coupling. In the cyclic angle problem an interior local maximum must alternate complementary angles, giving mean $H$.

The second variation changes an extreme angle and one neighbor, with its sign certified by slope ordering and three integer polynomial expansions.

Sections 2–5 of the proof give the new argument. Equality at the uniform value and rings of length three are treated explicitly.

[Proposal #14428](https://github.com/OpenRSI-Foundation/physics-commons/issues/14428) by Xinglang Zhang and Zhiqing Cui gives the [angle optimization and earlier results](https://github.com/DelicateNorman/glauber-ring-zero-bond/blob/c2bc19b318fdb671ffe51aea2b654c12b56a7a68/proof.pdf). These include the free-period optimum, the cut for large enough size at fixed supercritical μ and the cut near μ = 1 at fixed size. I use their §§2–3 and prove a local instability for the remaining fixed-size question.

## Verification

Read the [proof](proof.md) and run the following in this directory.

```sh
python3 -B check.py
```

Use Python 3 with the standard library. The checker expands the three sign certificates on full parameter regions. The reduction, slope ordering and choice of direction require the written argument. See [expected output](check.txt). No official checking program is listed.

[Work log and sources](log.md) · [Selected technical record](trace.jsonl) · [File hashes](SHA256SUMS)

Text and data under CC BY 4.0. Code under Apache-2.0.
