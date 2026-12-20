# Scope, comparisons and attempts to break the result

The specification is [PC-90492](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90492), proposed by [Qingyun Qian in issue 3704](https://github.com/OpenRSI-Foundation/physics-commons/issues/3704). It permits selecting the starting tree by a classical coin and imposing one joint accepted fidelity. The historical score near 0.773258 in the proposal is a useful reference point from [QArena](https://qarena.ai/b/purify). We make no claim of an entry, validated score or record under that platform's separate rules.

### Earlier public solution and additional claim

While preparing the materials we found [Qingyun Qian, issue 4287](https://github.com/OpenRSI-Foundation/physics-commons/issues/4287) and checked the [pinned proof](https://github.com/QingyunQian/OpenProblemHunter/blob/caefb987d5bddbf5c670088d261ffabcbf4f9fe1/problems/PC-090492-six-pair-purification/proof.md). The same fixed-input value, supporting line, mixture and eleven-point polygon are already there. The new claim is in [continuum.md](continuum.md). In particular simply continuing the old list to better inputs fails at the last edge. We certify the additional tree and isolate the switch. The comparison is to the cited public version.

### Prior tools

- [Jansen et al., bilocal Clifford enumeration](https://arxiv.org/abs/2103.03669) and [Goodenough et al., graph codes](https://arxiv.org/abs/2303.11465) give important symmetry reductions for distillation. The present calculation needs the optimum over all conditional future actions for each syndrome, with a common support price across subtrees.
- [Hostens, Dehaene and De Moor](https://arxiv.org/abs/quant-ph/0408190) give the Clifford and modular framework. The binary implementation argument is included in the proof.
- A PPT relaxation as in [Rozpędek et al.](https://arxiv.org/abs/1803.10111) can allow more operations than the problem does. No PPT value or best-known circuit is used to bound this search.
- Our earlier [PC-2121 computation](https://github.com/DTitovAI/physics-commons-research/blob/1d7aa0c9ee1d3c5429fe29d082c4f3433c9e9727/pc-2121-pauli-sampling/convolution.md) suggested keeping the exact Pauli quotient. [PC-14213](https://github.com/OpenRSI-Foundation/physics-commons/issues/2818) suggested recording prefixes in one reference frame. Neither earlier result gives the optimization here.

### Adversarial checks

1. Could separate public results carry more information than the comparison? For every possible original label, Alice's next measurement is fair independently of that label conditional on the past. The additional bits can select later actions by ordinary randomization. They are included in the raw masses.
2. Could a noncanonical frame invalidate a cached value? The key transformation on checks acts simultaneously on the syndrome. The scalar calculation suppresses all changes of check basis and uses current symplectic coordinates. It agrees at the required supporting slope.
3. Could the last output frame require an operation after the last measurement? The pair of axes is checked for equality on both children of every last measurement, and its brackets against all five checks are tested. Only a Pauli correction depends on the last bit.
4. Could early discard, a rare outcome, or choosing the best input pair improve the bound? The recursion permits every nonzero measured Pauli each time, adds both branches and allows output correction after observing all outcomes. Extra checks on discarded pairs can always be ignored.
5. Could a transcription error survive regeneration? A separate Python replay uses only the rows and the original prior to count all outputs. An intentional unit change in one cell is rejected. This check does not rely on the C++ splitting routine.

The two upper calculations share the mathematical reduction. Both are internal computations. The package is offered for independent verification, in particular of the adaptive reduction and the two memoization equivalences. No general LOCC optimum, expert decision or formal verification is asserted.
