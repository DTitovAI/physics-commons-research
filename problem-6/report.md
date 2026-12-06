# Problem 6 report

The [proof](proof.md) excludes any lower face-state threshold for stabilizer codes with at most nine inputs and for finite trees of such single-output reductions. It includes nonidentical inputs in an invariant polytope and postselection. At nine inputs every connected corner-input equality is a composition of two five-input reductions. The result is an obstruction, with no new distillation code below the known threshold.

The positive control is the five-qubit code with certified lower endpoint $0.6547$ ([official verdict](check_output.txt), L1). The exact polynomial has critical point $\sqrt{3/7}$. No other numerical threshold is claimed. For sizes two to four and six to eight the connected corner tests are strictly inside the polytope. Padding by unused qubits does not improve the threshold. Ten to twenty-nine inputs remain unrestricted by the single-block computation except for the stated tree consequence.

[Reproduction commands and references](README.md#reproduction) · [Progress record](progress.md).
