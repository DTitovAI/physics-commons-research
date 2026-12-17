# Finite certificate for the nine-input converse

This is the computational lemma of [the proof](proof.md). All graph
lists and automorphism counts were generated from scratch. The assertion
being certified concerns the nonnegative integer gap in (1) of that
proof, with its stated strictness cases.

## Reproduction

In a directory containing the source and result files, run

```sh
./reproduce.sh
```

The script uses a C++17 compiler supporting 128-bit integers and the
ordinary shell utilities including shasum. Set CXX or THREADS to override
the defaults of clang++ and six threads. Assertions must remain enabled.
The script creates a fresh local rebuild directory and regenerates
the connected graph lists from the one-site graph. It checks the graph
digests in [covers.sha256](covers.sha256), regenerates their automorphism
counts, performs direct matrix-element tests, counts the order-nine filter
separately and recomputes every inequality. It compares the resulting
records byte for byte with the supplied reference records, apart from
timings and the filter count, which has explicit assertions. See
[reproduction.txt](reproduction.txt) for a completed fresh run.
The hash and record comparisons detect changes. The actual proof uses
the calculations and arguments below.

## 1. Covering the connected bases

Label a graph by its successive strictly lower triangle rows, with one
ternary digit per entry. Files g2.txt through g9.txt list connected
representatives, one graph per line. The one-site graph has no entries.
In graph form the dimension of the subspace supported entirely on a
set \(S\) equals
\[
 |S|-\operatorname{rank}G_{S^c,S}.
\]
This follows by setting the shift coordinates on \(S^c\) to zero and
imposing zero clock coordinates there as well. A splitting into a product
across this cut occurs precisely when the cut rank vanishes. Thus
connectivity and the partition into connected components of the input
Lagrangian are invariant under the local symplectic group and permutations.

Here is the induction used by [cover.cpp](cover.cpp). A connected graph
with at least two vertices has a vertex whose deletion leaves a connected
graph, by taking a leaf of a spanning tree. Write the matrix with that
vertex last as
\[
 \begin{pmatrix}G&u\\u^{\mathsf T}&0\end{pmatrix},\qquad u\ne0 .
\]
The subspace with zero last site is the hyperplane
\(C=\{(x,Gx):u^{\mathsf T}x=0\}\) of \(H_G\). By induction transform
\(H_G\) to a retained representative. The image of \(C\) is some
hyperplane of that representative. For each representative of order
\(m\) the generator tries all \((3^m-1)/2\) such hyperplanes via columns
whose first nonzero entry is one.

To justify using exactly one extension for a given hyperplane, consider
any Lagrangian extension with zero-last-site space \(C\) of dimension
\(m-1\). Projection onto the last plane is surjective, with kernel
\(C\). Lifting any last-plane vector into the extension and reducing
the old sites modulo \(C\) defines a map into \(C^\perp/C\). This is
well-defined by isotropy and the kernel property. The map negates the
symplectic form and so is an isomorphism of the two planes. Two such
maps differ by a symplectic change of coordinates on the last site, and
their graphs modulo \(C\) determine the extensions. This proves that the
column construction covers every connected class.

For pruning, suppose \(p\) is a permutation from graph \(G\) to graph
\(K\) and \(K'_{ij}=K_{p(i),p(j)}\). For diagonal matrices \(A,B,C_0,D\)
the exact local equivalence conditions are
\[
 C_0+DG=K'(A+BG),\qquad
 A_{ii}D_{ii}-B_{ii}(C_0)_{ii}=1\quad\text{for every }i. \tag{4}
\]
They express the image of \((x,Gx)\) by independent determinant-one
matrices at the sites. The site maps are invertible, so inclusion implies
equality of the Lagrangians. The search uses cut-rank histograms to
shortlist representatives, tests candidate permutations, solves the
linear part of (4) over the ternary field, and searches the attainable
first-site matrices. **Every deletion is conditioned on a direct check
of the permutation, every determinant and every entry of (4)** in the
function named local. A missed match would only retain an additional
representative. The proof of coverage therefore does not depend on
completeness of any hashing or permutation heuristic.

| Order | Extensions tried | Retained | Labelled connected Lagrangians |
|---:|---:|---:|---:|
|1| — |1|4|
|2|1|1|24|
|3|4|1|768|
|4|13|3|75,264|
|5|120|5|20,545,536|
|6|605|21|15,808,266,240|
|7|7,644|73|35,329,356,595,200|
|8|79,789|659|233,720,473,630,801,920|
|9|2,161,520|17,589|4,614,720,466,903,703,224,320|

## 2. Orbit count audit

A separate computation [mass.cpp](mass.cpp) checks the last column,
including connectedness. The total number of labelled Lagrangians in
dimension \(2m\) is \(L_m=\prod_{j=1}^m(3^j+1)\). Indeed, count
pairs of a Lagrangian and a nonzero vector in it. Each nonzero vector
belongs to \(L_{m-1}\) Lagrangians by reduction in its symplectic
orthogonal space modulo its span. Hence
\((3^m-1)L_m=(3^{2m}-1)L_{m-1}\), with \(L_0=1\).
Counting the connected component containing the first site gives
\[
 D_m=L_m-\sum_{j=1}^{m-1}\binom{m-1}{j-1}D_j L_{m-j}
\]
for the number of connected labelled Lagrangians.

The orbit size of a representative with automorphism group of order
\(h\) is \(24^m m!/h\). The one-site group has eight choices for a
nonzero first column and three choices for the second column. For
\(m\ge2\) the audit enumerates the permutations preserving counts of
words with each exact support, using one word per pair \(x,-x\) by
balanced ternary encoding. Given a permutation, it solves for the
\(2m\) variables in \(A,B\) alone. Each row of \(K'(A+BG)\) must be
a combination of the coordinate row and the corresponding row of \(G\).
These are independent for a connected graph. Any nonzero neighbor fixes
the coefficient of the graph row, and the diagonal fixes the coefficient
of the coordinate row. Thus \(C_0,D\) are determined.

For any solution of that linear system, the site determinants \(d_i\)
are equal. Isotropy of the image implies
\(\sum_i d_i e_i\wedge G_i=0\) in row notation, so
\((d_i-d_j)G_{ij}=0\) on every edge. Connectivity proves the claim.
It is enough to require determinant one at the first site. The audit
enumerates the image of the linear solution space in its four matrix
entries, counts determinant-one images and multiplies by the size of
the kernel. Summing over permitted permutations gives \(h\). The
files aut2.txt through aut9.txt give those values in graph order.
Every orbit sum equals \(D_m\) exactly. See [mass.txt](mass.txt).
This is a consistency check in addition to the extension proof.

## 3. Line calculation and order-nine filter

In [kernel.h](kernel.h), index a word by \(\sum_i x_i3^i\) starting at
\(i=0\). Two bit planes encode digits one and two. The graph image
\(Gz\) is tabulated by adding successive graph columns, and the
support size is a bit count of the union of the shift and clock
supports. For one fixed direction \(u\), form the integer array
\((-1)^h3^{m-h}\) of (2). A product of three-point Fourier transforms
computes (2) with the opposite character sign. For each triple \(A,B,C\)
the outputs are
\[
 A+B+C,\quad A+\omega B+\omega^2 C,\quad A+\omega^2 B+\omega C.
\]
Represent \(a+b\omega\) by \((a,b)\). Multiplication by \(\omega\)
is \((-b,a-b)\), and the norm squared is \(a^2-ab+b^2\).
[direct.cpp](direct.cpp) independently forms computational-basis entries
by summing all \(5^m\) nonzero cells of \((9\rho)^{\otimes m}\) with
the explicit basis phases. It compares both integer coefficients, after
clearing \(3^m\) and conjugating. This passed on every entry through
order four and 84 selected entries per larger size, as recorded in
[direct.txt](direct.txt).

In [verify.cpp](verify.cpp) the two sign symmetries permit
\((3^m-1)/2\) directions and \((3^m+1)/2\) centers. Through size eight
all such choices are tested on every representative. At size nine use
the inclusive condition \(8w_a\le w_b+w_c\). One may take
\(w_b\ge w_c\), choosing the smaller label for \(b\) in a tie.
Then \(w_b\ge4w_a\), so skip any graph with
\(4\min w>\max w\). For each permitted center scan the labels in
descending weight until \(w_b<4w_a\). The remaining point must be
\(c=-a-b\), which gives the exact test and the direction \(b-a\).
No degeneracy with \(b=a\) is possible since every weight is positive.
Group survivors by direction to reuse the Fourier transform.

Of 17,589 connected order-nine graphs, 2,178 pass the graph filter.
[count_filter.cpp](count_filter.cpp) counts the lines without identifying
opposite centers. It gives 223,197,630 strict probability inequalities
and 226,761,456 inclusive ones. The 2,338 inclusive lines with zero
center are fixed by center reversal. Consequently the reduced inclusive
count is \((226761456+2338)/2=113381897\), matching the exact check.

| Order | Lines tested | Minimum gap | Coherence cap in thousandths | Retained tuples |
|---:|---:|---:|---:|---:|
|1|2|0|750|1|
|2|20|31,680|686|1|
|3|182|147,456|750|3|
|4|4,920|816,480|834|10|
|5|73,810|8,110,080|893|19|
|6|2,790,060|37,748,736|955|28|
|7|87,289,166|318,504,960|972|130|
|8|7,091,947,120|2,076,180,480|989|1,052|
|9|113,381,897|30,953,963,520| — | — |

Only the one-site calculation has a zero gap. All other tested gaps
are strictly positive. See [validation.txt](validation.txt).

## 4. Products of connected components

For a line on a component put
\[
 \mu=\frac{|M|}{\sqrt{w_b w_c}},\qquad
 t=(w_a,w_b,w_c,|M|^2).
\]
The coherence \(\mu\) and each coordinate of \(t\) multiply across
components by tensor factorization. When a component has zero
direction it contributes the same positive weight to all three
diagonal entries and to \(|M|\). Removing it preserves the probability
filter and the sign of the gap. At least one component is active.
Exactly one is covered by the connected calculation.

For at least two active components, each has order at most eight.
The integers \(B_m\) in the cap column above are certified for every
line by the comparison
\[
 10^6 |M|^2\le B_m^2 w_b w_c.
\]
Thus \(\mu\le B_m/1000\). If the product coherence is at most \(5/9\)
then
\[
 18|M|\le10\sqrt{w_b w_c}\le5(w_b+w_c)<14w_a+5(w_b+w_c)
\]
for the product entries. This proves strict positivity.

For three or more active components, the function named many enumerates
nondecreasing sequences of component orders of total at most nine.
Every length of at least three is tested before extending, giving
67 partitions. In all cases \(9\prod B_m<5\prod 1000\).

For exactly two active components, put
\(B_* = \max_{1\le j\le9-m} B_j\) for a component of order \(m\).
A necessary condition for the product coherence to reach \(5/9\) is
\[
 81 B_*^2 |M|^2\ge 25\cdot10^6 w_b w_c.
\]
Retain the tuples satisfying that comparison, order the two noncentral
entries within each tuple, and remove duplicates. The retained counts
are in the table. For every size pair of total at most nine, compute
the coordinatewise products for each pair of retained tuples with
both possible relative orders of the noncentral entries. Simultaneously
interchanging the two noncentral entries never changes (1).
All 3,810 products had positive gap, with minimum 4,032. This argument
covers all disconnected graphs without enumerating their permutations.

## 5. Arithmetic bounds

All proof comparisons use integers. In particular the calculation never
rounds the coherent term or divides by a numerical probability.
For every direction the sum of absolute values of the input Fourier
coefficients satisfies
\[
 \sum_z 3^{m-h(z,u)}\le
 \sum_z 3^{m-\operatorname{wt}(z)}=5^m.
\]
Each intermediate Fourier entry combines a disjoint subset of these
terms with root-of-unity phases. Each of its two integer coordinates is
bounded by \(5^9=1,953,125\), and its squared norm is at most \(5^{18}\).
Signed 32-bit coordinates and 64-bit norm arithmetic suffice. On
products, scaled diagonal entries are again at most \(5^9\) and the
product of squared norms at most \(5^{18}\). The larger squared term
in the gap is bounded by \((24\cdot5^9)^2<2.2\cdot10^{15}\).

For the component tests at order eight, \(B_*=750\), so the largest
possible left-hand side of the retention test is
\(81\cdot750^2\cdot5^{16}<7\cdot10^{18}\). At order at most seven it
is bounded by \(81\cdot10^6\cdot5^{14}<5\cdot10^{17}\). The right
side is at most \(25\cdot10^6\cdot5^{16}<4\cdot10^{18}\).
All fit in signed 64 bits. The direct check uses the sum of absolute
entries of \((9\rho)^{\otimes m}\), equal to \(15^m\), also within
64 bits. Products of up to nine cap denominators, the connected-space
recurrence and total orbit sizes use signed 128-bit arithmetic. The
largest acting group has size \(24^9 9!<10^{18}\).
The small finite-field systems have at most 36 columns. Their bit planes
use 64-bit unsigned integers in cover.cpp. Wraparound of the unsigned
hash is harmless because of the final direct equivalence test.
