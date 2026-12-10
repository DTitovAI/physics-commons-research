# Pilot-wave relaxation with and without mixing

The [proof](proof.md) gives a periodically driven wave on a flat three-torus, positive in amplitude everywhere, whose period map is mixing and whose coarse relative entropy tends to zero. It also gives nonseparable, autonomous, flat examples with arbitrarily many occupied energies and permanent coarse imbalance. The flat driven result uses a geometric realization theorem from a 2026 preprint. [Abdelgalil and Georgiou, Corollary 3](https://arxiv.org/html/2609.06180v3)

Run the following in this directory with Python 3.12, NumPy and SymPy.

~~~
python verify.py
~~~

The [saved output](verification.json) covers the Schrödinger identities on a test segment and 160 grid checks of the static examples. The existence of mixing is established by the mathematical construction. The problem about typical autonomous spectra and a general relaxation timescale remains open. [Problem statement](https://openrsi.foundation/openrsi-physics/#commons/p/PC-390)
