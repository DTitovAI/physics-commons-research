# An all-syndrome nine-input obstruction to Strange-state distillation

Denis Titov · Independent researcher

## Result

Let $S=(|1\rangle-|2\rangle)/\sqrt{2}$ and $\rho_e=(1-e)|S\rangle\langle S|+eI/3$. Use fidelity $F(\sigma)=\langle S|\sigma|S\rangle$.

**One step.** Take at most nine independent qutrits with arbitrary individual $1/3\le e\le1$. Stabilizer operations with any stabilizer ancillas, postselection and one retained qutrit give
$$
F\le 7/9
$$
on every nonzero branch, including after a Clifford correction. The value is attained by forwarding a copy at $e=1/3$. For a pure stabilizer Choi branch on these inputs whose output lies in a connected graph factor of at least three sites, the stronger bound is $7/9-768/9765625$.

**Iteration.** If successive blocks use independent twirled outputs (with no shared quantum memory), the bound persists for arbitrary depth, even when the block and the accepted outcomes can change. In particular, every fixed single-syndrome code of Problem 100 with at most nine inputs has threshold at most $1/3$. A code improving on the ternary Golay threshold $0.38715434647\ldots$ must have at least ten inputs. The one-step ceiling is sharp as stated. We make no claim that a distillation threshold of $1/3$ is attainable with nine inputs.

The argument below gives a finite computer-assisted proof. The reproducer builds its own covering family from the empty graph and needs no database. The [provenance note](sources.md) describes an earlier exploratory calculation with an external table and the associated source-rule issue. This is a mathematical exclusion, with no request for a benchmark score.

## 1. Branches and graph representatives

Set $\omega=\exp(2\pi i/3)$. For vectors over $\mathbb F_3$ use $D(a,b)|z\rangle=\omega^{b\cdot(z+a/2)}|z+a\rangle$. Commutators are given by the alternating form and commuting displacements multiply by label addition. On one site $\sum_{a,b} D(a,b)=3A$, with $A|z\rangle=|-z\rangle$ by summing characters. Its sole odd line is $S$. Thus $\rho_*=\rho_{1/3}=(4I-3A)/9$ and its expectation of each nonidentity displacement is $-1/3$. This also follows by direct matrix multiplication. The state is real. A change of local symplectic frame permutes these displacements and preserves the expectation. Nontrivial phases will all be tested.

Take a product of Bell pairs with the input reference systems. Performing a stabilizer branch on the other halves gives its Choi state up to normalization. Each pure refined outcome is stabilizer. Indeed Clifford gates preserve the stabilizer, and a Pauli projection either has its predetermined outcome or replaces a noncommuting generator with the measured one after clearing its commutators from the others. Concretely, if the commutator functional is nonzero on the current maximal isotropic space, keep its codimension-one kernel and adjoin the measured vector with the selected character. Zero outcomes can be discarded. Tracing a subsystem is a mixture after measuring it in the computational basis. Stabilizer mixtures, forgotten outcomes and classical control are handled by this refinement and conditional averaging. Thus it suffices to treat any pure stabilizer on $m=n+1$ sites and any distinguished output.

Its projector has expansion $3^{-m}\sum_{u\in L}\chi(u)D(u)$ for a Lagrangian label space $L$ of dimension $m$ and a character $\chi$. We may use a graph presentation $L=\{(x,Gx)\}$ with symmetric zero-diagonal ternary $G$. Here are details of the reduction.

* In a generator matrix, a subset of $k$ site pairs of columns has rank at least $k$. The generator combinations vanishing there form an isotropic subspace on $m-k$ sites of dimension at most $m-k$.
* Choose one independent column per site. To see existence, induct on the number of pairs. If a nonempty proper subset is tight, first solve on it and then in the quotient by its span. The same rank inequalities in the quotient follow by adjoining the tight subset. Otherwise take any nonzero column from one pair and quotient by it. Every remaining nonempty subset had at least one rank to spare. The one-site assertion is immediate.
* Swap coordinates with a sign if needed by local determinant-one maps, so the chosen coordinates are the $x$ coordinates. Isotropy gives symmetry of the resulting graph, and diagonal entries are removed by local shears. Local symplectic maps and permutations preserve weights and permute all characters and output choices.

Disconnected graphs factor, including the character. The components missing the output give positive scalar factors at the full-rank input and cancel. For an isolated output the stabilizer overlap is at most $1/2$: parity sends a stabilizer eigenstate to itself at zero eigenvalue label and to an orthogonal state otherwise. We therefore check connected sizes two through ten.

## 2. A field transform for all choices at once

For $x\in\mathbb F_3^m$, let $w(x)$ count the sites where $(x_i,(Gx)_i)\ne(0,0)$. Compute the integers
$$
Z(y)=\sum_x 3^{m-w(x)}(-1)^{w(x)}\omega^{y\cdot x}.
$$
Signs of character labels are immaterial and $Z$ is real by pairing $x,-x$. It equals $9^m$ times the overlap of the normalized Choi projector with $\rho_*^{\otimes m}$. Write $Z_0(y,j)$ for the same sum restricted to $x_j=(Gx)_j=0$. This replaces the output test operator by $I/3$, so $Z_0>0$. For the normalized output $\sigma$ the Choi contraction (transposing the real input states) gives
$$
Z/Z_0=3\,\operatorname{Tr}(\rho_*\sigma)=1/3+2F(\sigma).
$$
Character orthogonality projects onto the two zero conditions:
$$
9 Z_0(y,j)=\sum_{a,b\in\mathbb F_3} Z(y+a e_j+b G_{j,*}).
$$
Thus we must check, at every $y,j$,
$$
D(y,j)=17\sum_{a,b}Z(y+a e_j+bG_{j,*})-81 Z(y)\ \ge0. \tag{1}
$$
The left side is $162Z_0(7/9-F)$. The identity includes multiplicities even for dependent directions.

The verified minima in [checks.txt](checks.txt) are over exactly the coordinates in (1). For $m=2,\ldots,10$ they are respectively
$$
0,\ 837,\ 1512,\ 4536,\ 7776,\ 19440,\ 31104,\ 77760,\ 124416 .
$$
Since $w(x)\ge\mathrm{wt}(x)$, the sum of absolute pre-transform weights is at most $(3+2)^m$. Hence $Z_0\le5^m$. Dividing the positive minima by $162\cdot5^m$ and taking the smallest gives the stated strict gap for $m\ge3$.

For $1/3\le e\le1$, each input is a mixture of $\rho_*$ and $I/3$. The latter is the uniform Weyl average of $\rho_*$. Input displacements simply change the Choi character and preserve the graph. A linear inequality against the unnormalized success state is preserved under all such mixtures. This proves the one-step statement including the strict gap when its graph hypothesis holds.

The uniform origin-fixing symplectic twirl permutes all eight nonidentity labels transitively. It preserves $F$ and returns a state of the above form with $e'=3(1-F)/2$. For completeness $e'$ can exceed one. Throughout $[1,3/2]$ these states are mixtures of $I/3$ and the twirl of $|0\rangle$, which has zero overlap with $S$. They can be supplied as stabilizer ancillas. This handles all independent future inputs and proves the iteration claim by induction, allowing conditioning on classical histories. The argument requires twirling or equivalent preparation between successive blocks. An unrestricted tree passing arbitrary untwirled states falls outside this iteration claim.

## 3. Generating a covering family

[generate.cpp](generate.cpp) starts with the empty graph. Suppose every graph on $m-1$ sites can be sent to a retained graph by a permutation and local $\mathrm{SL}(2,3)$ maps. Append a last vertex with coupling vector $v$ up to sign, including zero. This covers size $m$. To verify the extension step, write the old label pair as $(x,Gx+v u)$ with last pair $(u,v^\top x)$. Map the parent to $G'$ with blocks $A,B,C,D$ (including the permutation). Put $T=A+BG$. Then $x'=Tx+Bvu$, and the old momentum output is $G'x'+v'u$ where $v'=Dv-G'Bv$. Symplecticity gives $T^\top v'=v$ by pairing the original parent vectors against $(0,v)$. A shear adding $v'^\top Bv$ times $u$ to the last momentum changes it to $v'^\top x'$. Negating both last coordinates permits either sign. These are exactly the extensions in the induction. Balanced ternary indexes them by the absolute value of the signed number with digits $-1,0,1$ from zero through $(3^{m-1}-1)/2$.

The uncompressed count per level is the parent count times $(3^{m-1}+1)/2$. At level ten it is $18525\cdot9842=182323050$. The following safeguards separate coverage from the efficiency of finding equivalences.

1. Iterate through every extension index. A previously uncovered index starts a new representative. This includes disconnected parents. Each index marked covered has an explicit witness from a retained graph, including the identity for the seed.
2. Candidate maps are found by local shears, moving the measured site to the end, recursively recognizing a prefix and lifting symmetries of retained parents. The searches use four projective directions per nonisolated site. Generator storage uses elimination on the images of the two coordinate vectors per site. Missing a symmetry would cost space or time. Minimality of the list is unnecessary.
3. The function **verify** checks each new coverage label independently of its search path. It verifies the permutation, every determinant and each generator equation $Z'=G'X'$ modulo three. Invertibility and equal dimensions then give equality of the label spaces. The count of these tests must match the full uncompressed count. In the base-128 packing, an entry of $X'$ or $Z'$ is at most four since the diagonal of the source graph vanishes. Each digit of $2Z'+G'X'$ is at most $8+9\cdot8=80$. Ten digits fit in an unsigned 128-bit word. The graph indices here fit in a signed 32-bit integer by the recorded counts.
4. Only after generating a representative is its connectivity used to select it for output. [cover.txt](cover.txt) gives the complete level counts. The final row has 2,822,779 representatives, including 2,803,404 connected. Smaller connected components have already been tested. No external classification count is required in the induction.

## 4. Exact arithmetic and replay

[sweep.cpp](sweep.cpp) works on the resulting connected graphs. It splits $x$ into halves. At a site with $x_i=0$ the two partial neighbor sums cancel precisely when the positive and negative masks of one half equal the negative and positive masks of the other. This gives the weight by bit counts.

For the character transform, store $H(A+B\omega)=A$ at each partial frequency. The opposite frequency stores $A-B$ by conjugation. Multiplication by $\omega$ or $\omega^2$ then has stored value $(A-B)-A$ or $-(A-B)$ respectively. This gives the three butterfly lines in **transform**, with balanced digits $(-1,0,1)$ and the reversal of earlier frequencies implemented by $i\mapsto h-1-i$. Since $Z$ is real its stored component is exact. At any stage the value has absolute size at most $5^m$, by expanding the character sum directly since $H(1),H(\omega),H(\omega^2)$ are $1,0,-1$. Even the intermediate additions fit in signed 32 bits. The final $Z$ values are positive by the overlap formula. The largest positive term of (1) is at most $153\cdot5^{10}<2^{31}$.

For each output, sum along the output digit and also keep the maximum of the three entries. The nine-term sum is constant on that digit, so its worst comparison uses the maximum. The two remaining shifts are additions of the output row with its zero diagonal digit removed, evaluated by independent low and high digit tables. Every character is covered. For $m\le5$ the program additionally compares the whole transform and the minimum against direct sums.

[direct.cpp](direct.cpp) independently computes selected overlaps from graph-state amplitudes proportional to $\omega^{\sum_{i<j}G_{ij}z_iz_j+y\cdot z}$. It multiplies each site by $9\rho_*$ in the digit order $(-1,0,1)$. The real and imaginary parts of twice the phase are represented as integers $a$ and $b\sqrt{3}$. Taking the inner product and dividing by $4\cdot3^m$ gives $Z$. All intermediate inner products fit signed 64 bits, bounded in absolute value by $7\cdot 7^{10}3^{10}$ using the maximum absolute row sum seven. See [sample.txt](sample.txt). These checks supplement the complete inequality sweep.

[Reproduction](reproduce.sh) performs generation, sweep and sample check with no network access. The remaining range for Problem 100 is ten to thirty inputs.

## 5. Calibration from the original article

The exclusion itself uses only $e=1/3$. To check the comparison, take $x$ as the noise in [Prakash, equations (5.7)–(5.9)](https://arxiv.org/pdf/2003.02717). For the published map $x^3 P(x)/(2Q(x))$, direct multiplication gives
$$
x^2P(x)-2Q(x)=(3-x)(1-x)(3-2x)(3x^2-8x+6)
(11x^3-9x^2-3x+9)(15x^3-31x^2+33x-9).
$$
On $[0,2/5]$, $P,Q$ and all but the last factor on the right are strictly positive. [golay.py](golay.py) verifies each polynomial of degree $d$ after substituting $x=2t/(5+5t)$ and multiplying by $(1+t)^d$. Even the leading and constant coefficients are positive, including both endpoints. The final cubic is strictly increasing since its derivative has negative discriminant and positive leading coefficient. Its root is between $0.38715434647$ and $0.38715434648$ by rational evaluation. Below that root every positive iterate decreases and its limit must be zero. At that root the iteration has a positive fixed point. This supplies the reference comparison using only the main text of the article.
