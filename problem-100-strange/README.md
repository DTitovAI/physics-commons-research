# Recovering discarded outcomes in ternary Golay magic-state distillation

For eleven independent qutrit Strange states with depolarizing weight $e$, an ideal stabilizer measurement on the ternary Golay code has 88 single-site displacement syndromes that can be recovered. Accepting those and the usual zero syndrome raises the acceptance probability at zero noise from $1/1728$ to $23/1728$. The remaining noise is $(165/46)e^2+O(e^3)$. Among fixed, syndrome-dependent acceptance and Clifford-correction rules on this measurement with at least quadratic suppression, this is the largest possible acceptance at zero noise. [Proof and exact construction](proof.md)

At input $e=0.01$ and a required output $e\le 0.001$, the new rule uses **880.84** raw copies per accepted qutrit in expectation. Zero-syndrome postselection takes **20,459.28** and produces a cleaner output than required. The assumptions are independent input noise, ideal Clifford operations and perfect readout. Both numbers are one-round input counts. [Exact comparisons](audit.json)

The one-syndrome threshold of the original construction is **0.38715434647**. Our classification proves that every other Golay syndrome and Clifford correction has strictly higher output noise for every $0<e<1$. Any Clifford acting on a single pair of input sites before the measurement also fails to raise this threshold, for all syndromes and all decoder choices. The standalone 89-outcome rule has threshold **0.20857406761**. A switch to the 89-outcome rule after the standard protocol reaches $e\le 0.1$ retains the standard threshold and obtains the higher yield at low noise. The switch requires knowledge of the input noise and is outside the fixed-round benchmark.

## Official check

The submitted `protocol.json` specifies the first-site $X$ displacement as a single accepted outcome. The official checker gives **L1, 11/100**, threshold between **0.204214397020583** and **0.204214397020584**, and ideal acceptance **1/6912**. Running the same checker for all 88 nonzero branches gives the same result. The zero branch reproduces the published **L2, 30/100**. The multi-outcome yield and optimality statements have separate integer and polynomial checks. The frontier target of distilling through $e=2/5$ remains open. [Submitted witness](submission/protocol.json) · [Official verdict](check_output.txt) · [All 89 official checks](official-branches.json)

## Reproduction

Use Python 3 with NumPy and SymPy. The first four commands regenerate the tables and exact certificates. The last command runs a separately obtained copy of the official checker using its accompanying `check_data/zero_moments.cpp` and a system C++17 compiler. [OpenPhysics-Bench, OpenRSI Foundation (2026), pinned task release](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-qutrit-strange-distill/tree/be95b67d47489dbe972a2cbd52e68f862fc92a4e/task)

```sh
python golay.py
python verify.py
python tradeoff.py
python two_site.py
python replay.py /path/to/official/task/check.py
```

[Research log](log.md) · [Redacted execution record](trajectory.jsonl) · [All 21 exact polynomial profiles](profiles.json) · [Two-site Clifford results](two-site.json)

Denis Titov (DTitovAI), independent researcher, with OpenAI Codex (GPT-6). Original code is released under Apache-2.0. Original text and generated data are released under CC BY 4.0.
