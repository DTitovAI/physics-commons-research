# Technical work log · 2027-01-01 UTC

[PC-91680 · Two arm-length patterns of planar theta polymers](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91680) · [Xiaotian Li, problem proposal #17947](https://github.com/OpenRSI-Foundation/physics-commons/issues/17947) · [Beaton and Owczarek, Random sampling of self-avoiding theta-graphs, §5, (5.6)](https://arxiv.org/abs/2605.04367) · [Duminil-Copin, Glazman, Hammond and Manolescu, §3](https://www.unige.ch/~duminil/publi/nopolygon.pdf) · [Madras and Peters, On the Ratio Limit Theorem for Lattice Clusters](https://arxiv.org/abs/2612.09165)

1. Identified the fixed-arm requirement and the factor for removing labels. Checked the scope of (5.6), including its topological restriction in dimension three. Compared the fixed lengths with the counts summed over subdivisions.
2. Constructed equal-advance pairs of bridges, then balanced the cost of the three spacers and the unfolding losses. Used the type I/II walk pattern theorem on each designated arm, excluding the common vertices.
3. Compared changes on disjoint cubes within each residue class. Used whole replacement groups at critical weight before imposing the lengths. Tested the reverse count with a source-dependent denominator.
4. Verified both template pairs and compared small counts by two enumerations. The initial test required every sample to be nonempty. In the companion residue the lists (3,3,5) and (4,4,6) are empty. The corrected test checks exact counts and multiplicities separately. Existence for large lengths follows from the bridge construction.

The [trajectory](trace.jsonl) contains selected technical events, including intermediate and final proof text, source comparisons, executable inputs, times of recording and local output. It is a partial record. It does not contain every search, calculation or tool call. No official checking program is listed for this question.
