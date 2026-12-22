# Internal review of PC-90615

## Comparison

[The question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090615/) specifies recovery rate 1 and a transmission rate per neighbour. [Sudbury's 2001 abstract](https://doi.org/10.1239/jap/1011994194) describes the lower bound 1.5517 for the basic process. The proof here does not require access to the full text of that article. [Konno's lectures](https://www.math.kobe-u.ac.jp/publications/rlm03.pdf) discuss bounds and the renewal approach, including the survival side. [Swart's notes](https://arxiv.org/abs/1703.10007) give background on graphical constructions. The [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/4912) reports a numerical window calculation near 1.5627. We do not assume that the pilot uses our exact window convention. The pilot and literature comparison are separate from the proof.

The search included the problem and proposal numbers, the contact process on the line, lower bounds, Sudbury, 1.5517, 1.5627 and 1.58. No earlier rigorous 1.58 lower bound for this normalization was found in the material checked. The neighboring proposal [4195](https://github.com/OpenRSI-Foundation/physics-commons/issues/4195) is about oriented bond percolation. A numerical keyword hit on [4329](https://github.com/OpenRSI-Foundation/physics-commons/issues/4329) concerns quantum circuits. The comparison cannot guarantee a priority claim.

## Checks and failure modes

* An infection attempt on a vacant site that has two infected neighbors has twice the single-arrow rate. For the word with just the second bit occupied, using the first-bit indicator as the test function, the incoming coefficient is 2. Dropping the second arrow gives 1. The construction and test count both arrows separately.
* Edge death when the word is empty is the maximal retreat. It reveals a full tail. Reconstructing sets of occupied sites directly for each of the 8,190 words of lengths 1 through 12 confirmed the nearest occupied index, both shift operations and boundary-neighbour counts. This diagnostic is distinct from the complete 25-bit test.
* The corrector generator uses fast mask operations. The exact check instead enumerates every site and extends the word by ones using a wider integer before shifting. It also checks the sign of the full birth slope for every word. A wrong rounding choice can change the tested vector or fail the run. Acceptance depends only on verified integer inequalities.
* The trial vector passes a negative drift test at 1.58 and a positive one at 1.581. In particular this is not a claim that the original critical value is between those two numbers. The comparison is one-sided. Positive mean advance is only a limitation of the upper process.
* The memory restriction in the limitation is essential. The comparison fills **all** sites past a fixed window. The obstruction says nothing about longer windows, keeping information from past visits, or using another coupling. Nor does it address the survival bound of 1.90.

The result has undergone internal checks only. Expert review should include the moving-window coupling, integer verifier and the reflected half-line argument.
