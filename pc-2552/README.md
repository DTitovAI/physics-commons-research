# PC-2552 · Post-caustic quantum force with a fixed environment

Denis Titov · Independent researcher · assisted by OpenAI Codex

**Negative result for explicit classes of fixed scalar Schrödinger environments.** [Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-002552/) · [Proof](proof.md) · [Internal review](review.md) · [Technical log](log.md) · [Selected events](trace.jsonl) · [Test outputs](checks.txt)

Can a fixed environment suppress the quantum force uniformly over all incoming waves as the de Broglie wavelength becomes small compared with the potential scale? In the strong or finite-form-energy classes of §1, for every fixed interaction one can choose smooth initially separated particle packets moving toward one another. Both pass an occupied focus before they meet. The flight is short in ordinary time and of order one on the stipulated clock. The environment does not have time to remove the relevant interference for all choices of the two amplitudes.

With a fixed external potential and a fixed relative weight, at scaled time one the probability of $|D|>1/(\epsilon_j j^4)$ tends to one along speeds of order $2^j$. Thus a uniform decay rate is impossible there. Section 7 gives a positive lower limit under alternative assumptions that can allow an infinite-energy bath state. Section 8 handles the full acceleration deviation with additional smoothness. There is no claim about all conceivable environmental models or about a bath adjusted to the input. Large acceleration alone does not determine a discrepancy in positions.

The main step is (9)–(13). A complex mixing ratio gives a cubic that survives arbitrary higher spatial derivatives. The estimates on the evolution require only values and scaled first derivatives. Almost every fixed ratio in the chosen annulus works for each fixed environment.

Run the local consistency checks with Python 3.9 or newer, standard library only.

```sh
python3 -I -B check.py
python3 -I -B crosscheck.py
```

The card specifies expert verification. The two programs check algebra, sample scaling and free propagation. The analytic argument is in [proof.md](proof.md). The technical record is selective and has personal data and local identifiers removed. No independent verification is claimed.

