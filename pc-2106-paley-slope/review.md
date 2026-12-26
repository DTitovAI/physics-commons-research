# Internal review of the threshold test

The original infinitude question has a positive answer on the length class $11\bmod12$ by Prakash and Zurel. Their theorem for doubled ternary CSS codes does not itself establish the formula here for the other Hermitian class. The conclusion for $p=53$ is strictly positive slope, with no assertion that this slope is below one.

## Independent normalization

Write $A_w$ for the published weight counts and put $V=\sum A_w(-1/2)^w,\ D=\sum wA_w(-1/2)^w$. Differentiate the rational formula on the problem card. At zero the quotient inside the brackets is $-1$, the numerator logarithmic derivative is $-4p/3+D/V$, and the denominator logarithmic derivative is $-D/V$. Thus the direct slope is $p-3D/(2V)$. This check uses no graph-state Fourier symmetry.

The counts in the code are transcribed as pairs of weight and frequency from Table 5 of [Zurel, Jana and de Silva](https://arxiv.org/abs/2603.18560). Each total is $3^{p-1}$. The $5\bmod12$ slopes from those data are $5/2,\ 17/722,\ 29/2,\ 6929/1510322$ in order of length. The three $11\bmod12$ lengths in the table have zero derivative. The direct signed sums were evaluated independently only for lengths 5 and 17. They agree with both success and slope, catching an incorrect sign or a missing factor of 2 in the slope. Earlier finite examples themselves are not claimed as new.

## Attempts at failure

* The shifted code could contain a fixed nonzero word. Evaluation at the root 1 excludes this since the length is prime to 3.
* A Fourier phase error would change the two-site eigenspace. Diagonalization gives the factor $(-i)^{p+1}$ and the determinant character is positive. Contracting the other $p-1$ odd factors contributes exactly one.
* A restriction to four cosets does not in general commute with squaring the full matrix due to the deleted coordinate. Restricting further to opposite pairs eliminates that coordinate exactly. The finite checks use the full pair phases on the fixed configurations for 29 and 53.
* A vanishing first-order term could leave an order-two error. Even output requires an odd number of even factors. The one-even term vanishes identically if the two-site matrix is zero.

The criterion is finite but can require exponential time. No polynomial running time or uniform lower bound on the threshold is asserted.
