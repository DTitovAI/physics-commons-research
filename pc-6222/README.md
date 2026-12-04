# An optical entanglement witness for a finite electron energy window

Denis Titov (DTitovAI), independent researcher. Physics Commons PC-6222, theoretical partial result, 4 December 2026.

A free electron coherently excites two distinguishable optical modes of the same frequency, both initially in vacuum. Its measured energy decides which shots to retain. We give a test on a finite set of optical matrix elements that detects entanglement when the energy filter differs from a constant background on finitely many sidebands. It works for any strictly positive, possibly unequal transmissions through the two optical paths under pure loss. A quantitative version tolerates a calibrated deviation from a flat response at higher sidebands. [Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6222)

For a filter accepting the zero- and two-quantum sidebands with unit probability and all others with probability $1/2$, the conventional intensity correlation at mean emitted number one is $g^{(2)}=(e+3/2)/(e+1)>1$. The new test detects a negative partial transpose using just the sector spanning $|1,0\rangle,|2,1\rangle,|3,2\rangle$. It continues to certify negativity from the model if every response above the second sideband differs from its background by at most 0.005. To demonstrate the effect experimentally one would measure the indicated optical coherences. This contribution contains a prediction and a witness.

Read the [proof and measurement prescription](proof.md). Run `python3 -m pip install sympy==1.14.0` in a Python environment, then `python3 verify.py`. The program checks the two-mode loss channel and partial transpose independently of the moment calculation. [Exact output](checks.json) · [Research log](log.md) · [Redacted verification record](trajectory.jsonl)

OpenAI Codex (GPT-6) assisted with the research, derivation, literature search, writing and implementation.
