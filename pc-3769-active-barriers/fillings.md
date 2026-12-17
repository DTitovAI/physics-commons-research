# Extension to the entire open filling interval

Use the same Hamiltonian, sampling, fixed window, and definition of a mark on a four-particle core as in [the main proof](proof.md). We give a second, variable-spacing family. In this argument we do not need the tiling grammar away from a core.

**Corollary.** For every fixed $1/5<\nu<1/4$ there are sequences with $N/L\to\nu$ and $X/(NL)\to1/2$, a positive bulk density of type-2 blockages and no type-1 blockage for which both conclusions of the theorem hold at every fixed cut fraction. The *same* local matrix works simultaneously for all these fillings. Constants in probability bounds can depend on $\nu$.

## Resetting a separating pair

Allow any initial spacings $s_j=p_{j+1}-p_j\in\{4,5\}$ and place particles at the endpoints. For **reachability** every move can be decomposed into elementary moves of two particles by one step each in opposite directions, both destinations vacant, within the window. Indeed within each six-bit sector successive words sorted by integer value differ by one such move. This is a check of 22 links on 64 words, reproduced by `ports.py`. The Hamiltonian retains all matrix elements including direct jumps.

All cumulative displacements $a_j$ stay nonnegative. An elementary move on ordered ranks $u<v$ changes $a_u,\ldots,a_{v-1}$ by one, upwards for a squeeze and downwards for an expansion. Ranks do not cross. At a zero,
$$
 x_{j+1}-x_j=s_j+a_{j-1}+a_{j+1}\ge4 ,
$$
where the two outside sums are zero by convention. Expansion across it would require initial distance at most three, so cannot occur.

Call a cut $j$ a port if $s_{j-1}=s_j=s_{j+1}=5$. Select any disjoint set of such pairs. A port with $a_j=0$ can activate only by squeezing the pair $j,j+1$ from distance five, with $a_{j-1}=a_{j+1}=0$. Thus both particles were at their initial positions. While active they are at $p_j+a,p_{j+1}-a$ for $a=1$ or $2$. Indeed each outside neighbour then has distance at least six from the pair by the adjacent fives and nonnegativity. Until the pair resets, no move touches both a member and an outsider.

Cut at all selected ports. A *chamber* consists of the resulting consecutive particle indices. Use the component on the chamber's own span allowing vacant padding for its moves. For the construction below every chamber contains at least two particles. One can equivalently use the global windows with all other chambers vacant, which accounts for end effects. Resetting all active ports yields a product of words independently reachable in the chambers. To prove it, project an elementary history by replacing every active pair by its two original particles. Moves of such a pair, including activation and reset, disappear. Every remaining elementary move is still legal in its own chamber. Its endpoints and destinations do not use a reset site, since ranks on either side of a zero stay in their own spans and, at an active pair, the two adjacent sums are zero. Spectator bits do not prevent an allowed two-particle move. The same nonnegativity proof applies in an isolated chamber with padding, so its word never leaves its own span.

Conversely any chamber histories can be performed independently, keeping all selected ports idle. At the end each port with both endpoint particles at their initial positions can independently be left idle or squeezed by one or two. These are all possibilities and the description is unique by reading the $a_j$. Thus for counting one has a product of chamber alphabets with a three-way decoration at each available port. This is a statement about words. It does not drop interactions at idle ports from the Hamiltonian.

## Guarded four-particle cores

Use regularly spaced copies of the following nine successive spacings, with indices local to the copy,
$$
 5,\ 5,\ 5,\ 4,\ 5,\ 4,\ 5,\ 5,\ 5 .
$$
Select ports 1 and 7 in each copy. The chamber on indices 2 through 7 has outer guard particles at 2 and 7 and the four-particle core at 3 through 6. In the **reset** chamber consider the words with both guards at rest and the core in $W$ from Section 3 of the main proof. They are all reachable. Before resetting, each guard can also participate in its own exterior port pair. The core stays unchanged. Replace the 27-letter space by a basis adapted to $K$. Availability of either port depends only on the guards and the opposite chamber, hence is unchanged by this rotation.

Equivalently on the actual word the core test is zero cumulative displacement on either side of the core and membership of its four positions in $W$. To see the equivalence, resetting the two ports does not change those two sums. After reset, the intervening one-particle segments must then have zero displacement. This also gives the same one-sided implementation of the mark measurement as in Section 5.

On a positive mark the physical core is at distance at least six from all other particles, including guards that have moved outward. The internal Hamiltonian leaves $K$ invariant exactly as before. Exterior-only transitions preserve the breaks at the core. For example an elementary step at a port cannot involve a core particle, and a step crossing a core break would need distance at most five. For a direct exterior transition the entire window misses the core if it has two exterior particles and acts near that break. In a six-site decomposition it cannot cross into the core ranks. More explicitly, the nearest guard on the left is at most at $p_2$, while the first core particle is at least at $p_2+6$. The window's occupied ranks are exterior, and it cannot move any past the core. Their total displacement is unchanged. The corresponding assertion holds on the right. The internal term is $B$ without any dependence on port occupations.

For multiple marks the description by reset words and decorations shows the tensor product explicitly. At a marked chamber both guards are at rest in the reset coordinates. Each incident port's options now depend only on the exterior endpoint on that side. There is no constraint linking the two sides. The remaining intervals include the appropriate guards and choices of incident port occupations. Their physical supports are separated by the marked cores. As in the main proof any negative mark constraints are internal to intervals, so the Hamiltonian splits and the projectors commute.

In normalized trace each such chamber has conditional probability bounded below of being marked, uniformly over the exterior. Reveal all other chamber letters in the rotated alphabet and all decorations except its two incident ones. There are at most $9\cdot 2^{24}$ completions since its span is 24 sites. At least eight completions use the marked states with both ports idle. The same bound survives conditioning just on prior marks. The sequential comparison and both entropy proofs now apply verbatim once the copies have bounded spacing. The interior window argument also works. Take disjoint consecutive particle pairs and use either spacing-four or spacing-five squeezes. No window can flip two entire pairs in this support.

## Achieving a prescribed density

Put $\theta=1/\nu-4\in(0,1)$. Fix a period length $b$ in **spacings** so large that
$7< b\theta < b-2$.
Place the displayed nine-gap word at the start of each block of $b$ gaps and fill the remaining positions with fours and fives. In block $t\ge1$ choose a total of $\lfloor tb\theta\rfloor-\lfloor(t-1)b\theta\rfloor$ fives including the seven prescribed ones. The inequalities ensure feasibility. Take an increasing whole number of blocks, adding one terminal spacing if needed for even particle count. Discrepancies of prefix counts are bounded by $b+1$. Thus $p_i=(4+\theta)i+O_\nu(1)$, giving both limits. The designated motifs occur with bounded spacing. Each contains type-2 blockages with an active spacing-four pair, and all initial vacancy runs have length at most four.

For rarity, every selected chamber has at least the four interior particles still in its fixed span, even after port activations. These disjoint requirements have exponentially small joint probability in independent Bernoulli occupations of parameter $N/L$. Conditioning on $N,X$ costs a subexponential factor. Here are details avoiding a local limit assumption. The prescribed moment differs from $N(L-1)/2$ by $O_\nu(L)$. Reserve the first $m=\lceil L^{2/3}\rceil$ sites and place $r$ particles there, the nearest integer to $mN/L$. Fill the remaining sites with $N-r$ particles at a central first moment, giving at least $\binom{L-m}{N-r}/(1+L^2)$ choices by the weight argument in Section 2 (use a nearest central weight). The residual sum needed on the reserve differs from its own centre by $O_\nu(L)$ including rounding. Its feasible half-width is $r(m-r)/2\gg L$ and there are no integer gaps, by moving particles one step at a time from the left-packed to the right-packed word. Stirling's formula gives the claimed conditioning cost. Thus these components too occupy an exponentially small fraction of the charge sector.

The construction is sufficient at every filling. It makes no universality claim over all spatial arrangements of active barriers.
