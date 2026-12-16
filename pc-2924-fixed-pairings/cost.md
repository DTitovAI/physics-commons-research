# Measurement cost, phase sensitivity, and a converse

The estimates in [the proof](proof.md) use only specified means. If the nonzero Pauli coefficient counts for the $2N$ pulled-back generators are $m_{ip}$, at most
$$
 7N + 15(N-1) + 2\sum_{i,p}m_{ip}
$$
global settings suffice, with fixed dummy inputs on unused wires. The first term covers four separate bypass correlations per site and individual means. The second includes the three GHZ means and twelve one-axis changes per pair. The last counts single-output tilted settings. Repeated contexts may be merged. Settings count does not bound the number of repetitions needed for a statistical test of joint distributions. The proof needs only the means, which use all outcomes, including for the GHZ measurement. An exact finite specification by Pauli words is enough. For a target given through computable entries one may always include every word instead of deciding exact support.

* Clifford gates have $m_{ip}=1$ and $w=1$. Even for support of order $N$ the theorem gives $O(N^3\epsilon)$ infidelity with $O(N)$ settings.
* For depth $h$ and disjoint gates of arity at most $k$ per layer, $s\le\min(N,k^h)$ by tracing dependencies backwards. Thus $m_{ip}\le4^s$ and $w\le2^s$. At fixed $k,h$ both the setting count and the coefficient multiplying $\epsilon$ in the infidelity bound grow at most linearly in $N$.
* A two-qubit controlled phase of angle $\theta$ has, for the first output $X$, the pulled-back transposed operator
$$
 X\otimes|0\rangle\langle0|+
 (\cos\theta\,X+\sin\theta\,Y)\otimes|1\rangle\langle1|.
$$
The sign of the sine is fixed by the transpose in the Choi convention. With two such gates in parallel, complex conjugating just one generically changes the predicted correlations relative to the other. A test of output populations on computational inputs would miss the phases entirely.

## Linear order cannot be improved at fixed size

Take ideal wires and replace the physical operation with probability $q$ by the completely depolarizing map on all $N$ ports. This is an unflagged channel mixture. The calibration remains exact, and gate-route total variation in every setting is at most $q$. For **any** product encoder and decoder of the stated kind (even arbitrary joint encoders and decoders without side memory) the replacement branch is a constant channel, with normalized Choi state $I/d\otimes\rho$. Its overlap with any unitary Choi vector is exactly $1/d^2$. Hence loss is at least $q(1-1/d^2)$ for either orientation. A uniform guarantee of order $o(\epsilon)$ is impossible. This does not prove optimal dependence on $N$.
