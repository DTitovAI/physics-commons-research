# PC-90609 · Internal check of scope and proof

## Comparison

[Huai-Ming Yu's proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/4601) and the [Commons card](https://openrsi.foundation/openrsi-physics/commons/p/PC-090609/) specify numbered periodic sites, every $N\ge3$, $s\ge2$, and just the matched-peak swaps and recolorings. The mismatch test concerns the entire component. The proof handles all components, gives an algorithm for an input word, tests survival and counts the kernel. The total count before imposing the marks is an additional check.

[Srinivasan, Kundu and Balram, §IV, p. 13](https://arxiv.org/pdf/2612.18751v1#page=13) discuss the colored periodic Fredkin question after treating Motzkin chains. [Movassagh, Eq. (8)](https://arxiv.org/pdf/1609.09160v2#page=16) supplies the local colored moves in an open setting. The periodic one-color case appears in [Salberger and Korepin, §2.4.1](https://arxiv.org/pdf/1605.03842v1) and [Pronko, Theorem 1 and footnote 1](https://arxiv.org/pdf/2507.18291v2#page=5). These distinctions matter when specifying both the graph and the count. No flat step, boundary penalty, or extra color exchange has been introduced. A search using the periodic colored model, degeneracy, connected classes and the listed problem references did not identify a matching solution. This is a limited comparison, not a guarantee of priority.

## Checks of necessity

* **Frozen words.** For $s\ge2$ translating the numbered word beginning with $u_2$ and continuing with $N-1$ copies of $u_1$ changes the label. Neither word has an outgoing move.
* **Empty core.** With four sites the two orientations of the alternating word reduce to nothing. The last up parity differs. In a four-letter reduction with two first choices both ups have the same parity. This is the only point where commuting first deletions might exhaust the circle.
* **Nonempty core.** At $N=4$, the one-step translate of $u_1u_2u_1d_1$ has the same cyclic color word after deletion but the position parity attached to each surviving color changes. Treating the core as an ordinary two-color necklace would join distinct components.
* **Initially safe appearance.** The word $u_1u_1d_1d_2$ has no mismatch. Move the middle peak across the first letter to obtain $u_1d_1u_1d_2$, which has a mismatch. The entire component is killed. At $s=2,N=4$ the graph test finds 16 unmarked words in killed components.
* **Both sides of the cut.** If $P_a$ straddles the cut, label computation still drops the ordered up and down. The adjacent letter in a hop changes site by two modulo $N$. This preserves parity exactly in the even case. For odd length one must discard parity. At $N=3$ a hop uses all sites and moves the single remaining letter by a generator of the cyclic group.

## Cross-check of sufficiency

Another way to realize the packing step is to open the circle before a chosen surviving letter after a complete deletion schedule is fixed. No deleted pair can straddle that survivor. In each gap between consecutive survivors all deleted pairs are nested or disjoint, since the first of two crossing pairs could not have been adjacent when deleted. By induction an inner interval can be tiled by peaks. Pass these peaks across one endpoint of their enclosing pair and the enclosing pair becomes a peak too. Thus every gap becomes a stack of peaks. Moving stacks through the successive survivors packs them into one gap. For an empty core cut at the up of the final pair and use the same interval argument in the two intervening gaps. This also explains why the proof needs the freedom to pass **any** letter.

For the numerical check the union operation uses only literal one-step moves, without consulting a reduction. It uses every site as the start of a peak, includes wraparound recolorings and retains marked vertices. It then compares both directions of the label relation on all words. The additional trace calculation in §6 counts even the components killed by marks without inspecting the union data. In the example $s=2,N=4$, the total is 150, of which 108 are killed. The remaining 42 consist of 32 frozen, two empty and eight mobile pure-core labels.

The finite cases test the mathematical proof internally. There is no official checker verdict or independent expert review of this submission.
