# PC-1427 · Optimal sustained cooling with a lossy qubit

For the continuous local two-qubit model in [§1](proof.md), write $p$ for the thermal excitation of the plant, $\gamma,\kappa$ for the two relaxation rates, $g$ for the control norm bound, $l$ for the two-site coherence decay rate and $\Delta$ for the fixed exchange mismatch. Set
$$
 P(r)=1-p+\frac{p}{1+\gamma/\kappa+\gamma/r}.
$$
The best constant coupling gives $P(2g^2l/(l^2+\Delta^2))$. Free phase modulation gives $P(2g^2/l)$, even under the minimum-over-cycle criterion. The latter is also the optimum over all bounded measurable drives in the stated class for the asymptotic lower limit. A simultaneous pair drive cannot raise it. The proof handles any two positive relaxation rates. The optimal helper loss, if selectable for the driven design, is $2g$.

This is a proposed full solution for the specified interactions. Both off-diagonal parity blocks are available. The fixed diagonal energies cannot be retuned. Other Hamiltonian classes and objectives could give different answers.

* [Proof and references](proof.md) · [internal review](review.md) · [research record](log.md)
* Run `python3 -I -B check.py` with Python 3 and no third-party packages. [Code](check.py) · [output](checks.txt)
* [Selected technical events](trace.jsonl) · [checksums](SHA256SUMS)

Independent review is pending.
