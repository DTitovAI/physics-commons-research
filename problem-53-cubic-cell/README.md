# A 16-center cubic-cell capacity and density bounds for 17 through 20 centers in five dimensions

Denis Titov, independent researcher. Partial result for OpenPhysics-Bench Problem 53.

Normalize the sphere diameter to \(\sqrt{2}\). The checkerboard lattice \(D_5=\{z\in\mathbb Z^5:\sum_i z_i\in2\mathbb Z\}\) has number density \(1/2\). At fixed diameter the relative packing fraction equals the relative number density.

**Theorem.** A cubic period cell of side two contains at most 16 center representatives. This maximum is attained. For a cubic period cell of *any* side length containing exactly 17, 18, 19 or 20 representatives, the respective packing density ratios to \(D_5\) are strictly less than 0.99734, 0.98961, 0.99047 or 0.99697. All center coordinates vary continuously. A period cell can be nonprimitive. The general benchmark question of a periodic packing denser than \(D_5\) remains open.

## An inequality on the flat torus

Take the torus \(\mathbb R^5/(2\mathbb Z)^5\). For a difference of two points let \(t_i\in[0,1]\) be the distance in coordinate \(i\) to the nearest even integer. The squared distance to the nearest periodic copy is \(\sum_i t_i^2\). Write \(y_i=\cos(\pi t_i)\) and let \(e_j(y)\) be the elementary symmetric polynomial of degree \(j\). Each row of the table below uses the kernel
\[
                  F=1+(a e_1+b e_2+c e_3)/1000 .
\]
Each product of distinct coordinate cosines is an average of torus characters with nonnegative weights. Summing a character on all ordered differences of \(M\) points gives the squared modulus of its character sum. The constant term contributes \(M^2\). All three coefficients are positive. Consequently
\[
                 \sum_{i,j=1}^M F(x_i-x_j)\ge M^2,
                 \qquad F(0)=1+(5a+10b+10c)/1000 .
\]
The two exact interval checks certify the pointwise implication
\[
             \sum_i t_i^2\ge q\quad\Longrightarrow\quad
             F(x)\le \epsilon .                                    \tag{1}
\]
The entries for \(q\) and \(\epsilon\) are exact terminating decimals.

| Target population \(N\) | \(q\) | \(a\) | \(b\) | \(c\) | \(\epsilon\) | Certified bound on \(M\) |
| --- | --- | --- | --- | --- | --- | --- |
| 17 | 1.950 | 1000 | 700 | 300 | 0.060 | 797/47 |
| 18 | 1.900 | 1134 | 776 | 309 | 0.026 | 8747/487 |
| 19 | 1.860 | 1220 | 828 | 319 | 0.022 | 9274/489 |
| 20 | 1.827 | 1312 | 887 | 331 | 0.012 | 4932/247 |

If all distinct pairs have squared distance at least \(q\), then
\[
                M^2\le F(0)M+\epsilon M(M-1),
                \qquad M\le\frac{F(0)-\epsilon}{1-\epsilon}<N
\]
for nonempty configurations. Thus among any \(N\) centers in the side-two torus some pair has squared distance *strictly less* than the corresponding \(q\).

For physical diameter \(\sqrt2\), the first row bounds the capacity of a side-two cell by 16. The 16 even-weight binary vectors in \(\{0,1\}^5\) attain the bound. In a cube of arbitrary side \(s\), rescale all coordinates by \(2/s\). The squared separation becomes at least \(8/s^2\). A configuration of \(N\) representatives therefore has \(s>\sqrt{8/q}\). Its density ratio to \(D_5\) satisfies
\[
              R_N=2N/s^5 < (N/16)(q/2)^{5/2}.
\]
Squaring gives an exact rational for each upper bound. For example, when \(N=17\) the squared ratio is strictly below \(26074793511/26214400000\). All four rational bounds are printed by the primary verifier.

## Replaying the interval certificate

Both programs use Python 3.9+ and the standard library. They bound whole boxes of continuous coordinate differences. The linear program used to select the Fourier coefficients plays no role in verification.

1. Run `python3 -I verify_cell.py`. Starting at \([0,1]^5\), the program discards a box when its maximum squared norm is strictly below \(q\). On every remaining box, monotonicity of cosine bounds each \(y_i\) by its two endpoint cosines. The polynomial \(F\) is affine in each variable separately, so its maximum on this product of intervals occurs at a vertex. Integer square roots and the half-angle identity enclose all dyadic endpoint cosines. Rounding is outward. Since \(1000|\partial F/\partial y_i|\le a+4b+6c\), the verifier can evaluate at the lower cosine endpoints and add the corresponding rational error. It accepts a box if all vertices certify \(F\le\epsilon\), and otherwise bisects all five coordinates. The test includes the separation boundary. The terminal boxes have total volume one when their permutation multiplicities are included. Splitting closed boxes also covers all boundary points.
2. Run `python3 -I crosscheck.py`. This second implementation subdivides each coordinate in thirds. It obtains rational cosine enclosures from Taylor's alternating series and bounds \(\pi\) using Machin's arctangent identity. Set \(p_i=(1-y_i)/2\), and let \(K\) be the sum of five independent Bernoulli variables with these parameters. For \(w_j\) equal to \(1000F\) at a vertex with \(j\) negative cosines, multilinear interpolation gives \(1000F=\mathbb E[w_K]\). The absolute derivative in any \(p_i\) is at most \(\max_j|w_{j+1}-w_j|\). For example, in the first row \(5F\) has vertex values \((80,24,0,-4,0,0)\). Each replay uses a different subdivision and enclosure calculation for the same four inequalities.

## An explicit collective exchange

Start from the 16 even-weight binary centers modulo \(2\mathbb Z^5\). Keep the eight representatives with first coordinate zero. Translate the eight with first coordinate one by \((0,1/2,1/2,1/2,1/2)\). Within either layer the pairwise squared distances, including periodic copies, are at least two. Between layers the first wrapped difference has magnitude one and the other four have magnitude \(1/2\), yielding squared distance two. Identical representatives in different cells are separated by at least two. This gives a concrete exchange of eight old centers for eight new ones.

Run `python3 -I trade.py` to compare the stored rational coordinates with this construction and check all 120 representative pairs directly. The official participant command `python3 -I check.py submission` gives a valid witness at L2, with 0 points and squared density ratio exactly one. The upper bounds follow from (1). [Checker output](check_output.txt)

## Relation to earlier work

The previous submission bounds occupations of specified vertical columns over a dilated lattice with unrestricted periods. Here the period cell is cubic and individual centers can move in every coordinate. The exclusions apply to all rescalings of cubes with 17 through 20 centers. Other cell shapes and the remaining populations at arbitrary scale require their own arguments. [Previous submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/403)

Fourier positivity is a standard sphere-packing bound. Cohn and Rajagopal describe other five-dimensional packings reaching the known density, while Salmon studies packings with prescribed translations. The numerical thresholds here come from the displayed kernel and the two exact replays. [Cohn and Elkies](https://arxiv.org/abs/math/0110009), [Cohn and Rajagopal](https://arxiv.org/html/2412.00937v3), [Salmon](https://arxiv.org/abs/2607.25254), [OpenPhysics-Bench Problem 53](https://openrsi.foundation/openrsi-physics/#task-frontier-d5-packing)
