# PC-1432 · How many equally noisy qubits suffice for cooling?

With identical thermal amplitude baths and a product Gibbs input, use one operator-norm bound $g$ for the entire drive, including all auxiliary processing. Write $G=g/\Gamma$ for the budget in relaxation-rate units. The objective is plant ground probability at a fixed positive deadline.

* At fixed $G$, even unbounded controller size leaves a positive excitation floor. A terminal heating event gives a bound independent of the number of helpers.
* As $G$ grows, order $\log G$ warm helper qubits are necessary and sufficient to reach terminal excitation of order $1/G$. Allowing total norm linear in $K$ gives order $1/K$ error. Three independently processed groups and a final four-site gate achieve the upper order with all local noise kept on.
* For finite $K$ the [proof](proof.md) gives explicit upper and lower bounds, a weak-control law and a grid refinement with certified discretization error.

Proposed full solution of the specified benchmark. The Hamiltonian budget permits many-body interactions. Exact optimal constants, hardware-level gate counts and a two-body locality restriction are outside the scaling claim.

[Internal review](review.md) · [research record](log.md) · [selected technical events](trace.jsonl) · [checksums](SHA256SUMS)

Run `python3 -I -B check.py` with the Python 3 standard library. [Checks](check.py) · [output](checks.txt). Independent review is pending.
