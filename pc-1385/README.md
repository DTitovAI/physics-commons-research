# A finite-threshold entropy bound for monitored quantum currents

For a stationary finite-dimensional Lindblad process with thermally paired channels and positive current drift, we derive a lower bound on the relative variance of the first time an accumulated current crosses a finite threshold. Negative jumps and overshoot are allowed. The general bound uses the mean stopped bath entropy plus a stationary-reference endpoint entropy. Its remaining inputs can be obtained from the finite-dimensional generator and the threshold. It does not require computing the unknown variance or solving an infinite first-passage problem. [Theorem (1) and proof](proof.md)

The proof bounds the information available before stopping by the integrated asymmetric jump traffic. An operator Poisson equation compares this cost to the stopped entropy, and a second response calculation controls the overshoot and the terminal quantum state. The bound yields the steady-state classical first-passage uncertainty relation for edge-resolved classical chains as the threshold increases. For small thresholds its conservative form can vanish. A sharper version applies when the counted forward jump resets to a fixed state. [Endpoint form (3)](proof.md)

For a stationary driven qubit with upward and downward rates 1/4 and 3/4 and Rabi frequency $1/\sqrt2$, the exact mean and variance of the first time to net emission count $a$ are $8a-5/2$ and $104a-101/4$. The product of stopped reference entropy and relative variance is above 2 at thresholds 1–3 and below 2 from threshold 4 onward. The corrected inequality holds at every threshold. The example isolates the effect of starting in steady state. [Derivation](qubit.md) · [Verified values](verification.json)

## Reproduction

Run the following with Python 3.12, SymPy, NumPy and SciPy.

~~~sh
python verify.py
~~~

The script differentiates the tilted spectral equations, independently solves three stationary Poisson systems and checks the uncertainty inequality for all positive integer thresholds in the qubit example. Separate numerical first-passage matrix evolutions check five thresholds with two lower cutoffs. The general result is a mathematical submission for expert review. [Research history](trajectory.jsonl) · [PC-1385](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1385)
