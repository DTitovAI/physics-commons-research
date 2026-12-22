# Pooled bunched Bell heralds from four single photons

Denis Titov · Independent researcher

**Partial result for Problem 91.** Count the disjoint events where two photons reach a single measured mode and every other measured mode is empty, and the retained state is an exact dual-rail Bell pair under the allowed corrections. Count each event once. Use any fixed passive interferometer in the problem, any finite number of vacuum modes, arbitrary complex entries and a choice of pairing and local unitaries that may vary with the outcome.

**Theorem 1.** The sum of the probabilities of all these events is strictly below \(231/2000\). The previous bound in [#485](https://github.com/OpenRSI-Foundation/physics-commons/issues/485) was \(2\sqrt3/27\). In particular a device achieving \(3/16\) in total must obtain strictly more than \(9/125\) from events in distinct detectors.

**Theorem 2.** Count just the successful bunched events whose measured row has four equal input moduli. Their pooled probability is at most \(1/9\), and the bound is sharp. No restriction is placed on any other row. The phases may differ, even between the four entries of one row. Equality forces a single active measured mode. This is a restriction on the counted rows of the original interferometer, not on the available output corrections.

The second theorem does not establish the sharp pooled constant for arbitrary rows. The first theorem leaves it in \([1/9,231/2000)\). Neither theorem changes the full task optimum.

## 1. Reduction and a common inverse moment

Write \(A\) for the four retained rows of the four occupied columns, \(B\) for all other rows, \(G=A^\dagger A,\ D=B^\dagger B=I-G\). For one bunched detection row \(x\), put \(p_i=|x_i|^2,\ t=\sum_i p_i,\ r=4(\prod_i p_i)^{1/4}\le t\). Write
\[
 M_{ii}=0,\qquad M_{ij}=2x_l x_m\quad(\{i,j,l,m\}=\{1,2,3,4\}).
\]
Expanding the raw permanent in its two retained slots gives \(Q=AMA^T\). Transposes without conjugation are intentional. An eligible pairing and the equal Schmidt coefficients imply \(QQ^\dagger=\lambda I\). For a nonzero success the bunched probability is \(\lambda\), since the sum on distinct unordered retained rails is half the Frobenius norm squared and the repeated measured mode costs a further factor of two. In particular \(A,M\) are invertible. If any \(x_i=0\) then M has rank at most two. Hence all four entries are nonzero.

Put \(X=\mathrm{diag}(x)\) and let J be the all-ones matrix. Then \(M=2(\prod_i x_i)X^{-1}(J-I)X^{-1}\). Taking determinants gives
\[
 \lambda=|\det A|\sqrt{|\det M|}=f r^2,\qquad
 f=\sqrt{3\det G}/4,\qquad k=\frac3{2\sqrt f},\qquad k^4=\frac{27}{\det G}.
\]
These last two parameters are common to every row. A further consequence is
\[
 M\bar G M^\dagger=\lambda G^{-1},\qquad m=xG^{-1}x^\dagger\ \ge\ kr. \tag{1}
\]
For the inequality write \(M=A^{-1}Q A^{-T}\), so
\(24|\prod_i x_i|=|x M x^T|\le \sqrt\lambda\,m\).
This step tests the successful row against itself in the inverse metric of the same device.

Write the four eigenvalues of \(G\) as \(a\le g_2\le g_3\le g_4\le1\), and \(y=g_2g_3g_4\). One success already implies
\[
 a\le1/k,\qquad y\ge 27a^3,\qquad k\ge3. \tag{2}
\]
Indeed after diagonal rephasing and division by \(\sqrt\lambda\) the matrix M has one positive and three negative eigenvalues by congruence. Its trace is zero. Its largest singular value \(h\) is the sum of the other three. Their product times \(h\) is \(1/\det G\). Thus \(h^4\ge27/\det G\) by AM–GM, whereas \(h\le 1/a\) by the factorization through Q. This proves the first two statements, and \(27/k^4=ay\le1/k\) proves the third. The zero-success case is immediate throughout.

## 2. Three estimates for arbitrary rows

Let \(R=\sum_{\rm success} r^2,\ P=fR\), counting only bunched successes. Define
\[
 T=\mathrm{tr}(D^2),\quad W=\mathrm{tr}(D^2G^{-1}),\quad S=\mathrm{tr}D,\quad H=\mathrm{tr}(G^{-1}).
\]
Then
\[
 R\le T,\qquad kR\le W,\qquad
 PH+\frac{9R^2}{4S}\le3T. \tag{3}
\]
For the first two, in an eigenbasis of G write the measured matrix as an isometry times \(\mathrm{diag}(\sqrt{d_i})\), where \(d_i=1-g_i,\ g_1=a\). Pad by zero measured rows if needed. For each row the squared isometry entries \(w_i\) sum to at most one and the column sums across rows are one. Complete each row's weights to a probability measure with loss zero. Then \(t=\sum w_i d_i,\ m=\sum w_i d_i/(1-d_i)\). Jensen bounds \(t^2\) by the mean of \(d_i^2\). The two functions \(d\) and \(d/(1-d)\) are increasing, so \(tm\le\sum w_i d_i^2/(1-d_i)\) by nonnegative covariance. Sum using \(kr^2\le tm\).

For the last estimate in (3), \(\bar G\preceq I-x^T\bar x\). Taking the trace in (1) gives
\[
 \lambda H\le\|M\|_F^2-\|Mx^T\|^2
 =8\sum_{i<j}p_i p_j-36\sum_{i<j<l}p_i p_j p_l
 \le 3t^2-\tfrac94 r^3.
\]
The first symmetric sum is at most \(3t^2/8\) and the second is at least \(4(\prod p_i)^{3/4}\). Now \(\sum r^3\ge R^2/\sum r\ge R^2/S\) by Cauchy–Schwarz.

## 3. A two-slope estimate

The following refinement keeps a leading loss separate. Put \(L=1-a,\ B_0=1-y\). If \(y>a,\ ky>1,\ y<1\), put
\[
 u=\frac1{ak}\ge1,\quad v=\frac1{yk}<1,\quad
 \beta=\max\left\{v^2,\;1-\frac{(1-v)(y-a)^2}
 {B_0[L(u-1)+B_0(1-v)]}\right\}.
\]
Then
\[
 R\le L^2+\beta \sum_{i>1}d_i^2. \tag{4}
\]
To prove it, fix a row, let \(z=w_1\) and choose \(\rho\) by \((1-z)\rho^2=\sum_{i>1}w_i d_i^2\), taking zero at \(z=1\). Each other eigenvalue is at least y, hence \(0\le\rho\le B_0<L\). Apply Cauchy–Schwarz to the remaining weighted losses and use both \(r\le t\) and \(r\le m/k\):
\[
 r\le\min\{Lz+\rho(1-z),\, Lu z+\rho v(1-z)\}.
\]
For fixed \(\rho>0\) the two lines meet at \(z_0=\rho(1-v)/[L(u-1)+\rho(1-v)]\). On each of the two intervals the square of the smaller line is convex. To bound it by \(L^2z+\beta \rho^2(1-z)\) check the endpoints and the crossing. The endpoints follow from \(\beta\ge v^2\). At the crossing it suffices that
\[
 1-\beta\le z_0 (L-\rho)^2/\rho^2,
\]
by the exact variance of a two-point distribution. The right hand side is decreasing in \(\rho\) since it is \((1-v)(L-\rho)^2/\{\rho[L(u-1)+\rho(1-v)]\}\). Its value at \(B_0\) gives the stated coefficient. The zero \(\rho\) case follows from \(z^2\le z\). Summing the row bound proves (4).

We use a second linear majorant for the same minimum. Set
\[
 d_*=\frac{(1-v)(y-a)^2}{B_0[L(u-1)+B_0(1-v)]},\quad
 \Delta=(1-d_*-v^2)_+\frac{L B_0(u-1)}{1-v}.
\]
Then
\[
 R\le L^2+\Delta+v^2\sum_{i>1} d_i^2. \tag{5}
\]
Use the line \((L^2+\Delta)z+\rho^2 v^2(1-z)\). Both endpoints work. At a nontrivial crossing the extra cost needed in the first coefficient is at most
\[
 (1-d_*-v^2)_+\rho^2(1-z_0)/z_0
 =(1-d_*-v^2)_+\rho L(u-1)/(1-v)\le\Delta.
\]
For \(u=1\) the lower line itself gives (5) by convexity. If \(y=1\), all losses except the first vanish and \(R\le L^2\) suffices.

## 4. A test for one dominant detector

By the row isometry bound \(t\le L\), and \(G\preceq I-x^\dagger x\) implies \(m\ge t/(1-t)\). Evaluate the matrix identity (1) on x again, retaining the loss along this very row:
\[
 f r^2\,t/(1-t)\le \lambda m\le
 36\sum_{i<j<l}p_i p_j p_l - |24\prod_i x_i|^2
 \le \tfrac94(t^3-r^4).
\]
Here the upper bound on the symmetric sum follows by averaging two unequal entries at fixed sum, or by Maclaurin's inequality.

For any \(1/2\le M_0\le L_0\), where \(L_0\ge L\) and \(L_0<1\), put
\(\phi(s)=(1-s)(s^2-M_0^4/s)\).
The following test gives \(r<M_0\) for every successful row:
\[
 \phi'(L_0)=2L_0-3L_0^2+M_0^4/L_0^2\ge0,\qquad
 \phi(L_0)<4 f M_0^2/9.
\]
Indeed \(\phi''(s)=2-6s-2M_0^4/s^3<0\) for \(s\ge M_0\), so \(\phi\) is increasing on the test interval. A row with \(r\ge M_0\) would require \(\phi(t)\ge4f M_0^2/9\) there. Once the test succeeds, concentration at the upper limit under \(\sum r\le S\) gives
\[
 R\le M_0^2+(S-M_0)_+^2. \tag{6}
\]
For \(M_0<S<2M_0\) this follows by transferring mass to the larger of two entries until one vanishes or reaches the cap. For \(S\ge2M_0\) use \(R\le M_0 S\). For \(S\le M_0\) use \(R\le S^2\).

## 5. Exact finite check of the general constant

At fixed product y, the other three squared losses sum to at most
\[
 C(y)=\max_{1\le n\le3} n(1-y^{1/n})^2.
\]
Indeed for two interior eigenvalues with product fixed the sum of squared losses is a strictly convex quadratic in their sum, which varies locally in both directions if the eigenvalues differ. Thus at a maximum on the product surface in \((0,1]^3\) all entries below one are equal. We may drop the ordering constraint for this step. Also
\[
 T\le L^2+C(y),\quad W\le L^2/a+B_0^2/y,\quad
 H\ge1/a+3/y^{1/3},\quad S\le L+3(1-y^{1/3}).
\]
The last two follow from AM–GM. For W the contribution of an eigenvalue \(g=e^{-s}\) is \(2(\cosh s-1)\), superadditive on \(s\ge0\) by the addition formula.

Here is the full scalar exclusion checked by the companion programs. Suppose \(P\ge p_0=231/2000\). Substitute \(P\ge p_0,\ R\ge p_0/f\) in (3) through (6). Any one of
\[
 fT<p_0,\qquad fW<kp_0,\qquad
 p_0 H+9(p_0/f)^2/(4S)>3T,\qquad
 f[L^2+\beta C(y)]<p_0
\]
is a contradiction. We also exclude boxes by \(f[L^2+\Delta+v^2 C(y)]<p_0\) from (5), or by \(f[M_0^2+(S-M_0)_+^2]<p_0\) when (6) is certified. Use both two-slope tests only on their stated domain, with the trivial endpoint at \(y=1\). The first three may use the preceding estimates for T,W,H,S. We use \(T\le4\) as an additional shortcut.

The finite arithmetic is part of the proof. Run [bounds.py](bounds.py) with Python 3. It recursively quarters the unit square with coordinates \(a,y^{1/6}\), discarding boxes outside (2) or excluded by one of the tests. Quantities use outward integer bounds at scale \(2^{44}\), with the target rounded down. A lower bound for k comes from the upper bound for f. For the gain subtracted from one in \(\beta\), decrease \(1-v\) first in both numerator and denominator, then increase \(L,B_0,u\) and decrease \(y-a\). All steps are monotone in the indicated direction. When bounding \(\Delta\) from above use a **lower** bound for \(v^2\) inside the positive part and upper bounds for v in the other factors. For (6), \(L_0\) is the upper endpoint of L and the two tests use a lower bound for f. Zero denominators skip the test or cause subdivision. The exact area check covers the closed square by 7,666 leaves at depth at most 15. See [verified.txt](verified.txt).

Independently of this rounding, [crosscheck.py](crosscheck.py) uses rational endpoints with \(a=b^4/3,\ y=w^{12}\). By (2) it suffices to cover \(0<b\le w\le1\). Now \(f=b^2 w^6/4,\ k=3/(bw^3)\). A floating-point guess for \(M_0\) is only a proposal. The range and both sign conditions are checked with exact fractions. The second implementation bisects rectangles, obtains 6,807 leaves and checks exact area one. See [crosscheck.txt](crosscheck.txt). These are two internal implementations of the same inequalities. They do not replace the optical reduction.

## 6. Sharp result for rows of equal input intensity

In this section sum only the stated successful subfamily. For such a row \(r=t\) in our notation. Set \(w=x^\dagger/\sqrt t\). By input rephasing one can make x real and constant, so \(M=(t/2)(4ww^\dagger-I)\) in those coordinates, up to an irrelevant common phase. Formula (1) on w gives
\[
 w^\dagger G^{-1} w=k^2 w^\dagger G w.
\]
Cauchy–Schwarz gives \(w^\dagger G w\ge1/k\) and hence \(t\le 1-1/k=:A_0\).

Choose the largest counted row, with squared norm t. For any other counted row let z denote its normalized conjugate transpose and \(c=|w^\dagger z|^2\). Its own inverse moment gives \(z^\dagger G^{-1}z\ge k\). Apply (1) for the largest row to z. In the real-x coordinates \(\bar G\preceq I-tww^\dagger\), so
\[
 4fk\le 1+(8-9t)c.
\]
In particular for \(3\le k\le 11/2\), \(8-9t>0\) and \(c\ge(9/k-1)/(8-9t)\). Projecting all the measured rows onto w shows that the sum of their squared norms times their respective overlaps c, excluding the chosen row, is at most \(A_0-t\). Thus, using each remaining squared norm at most t,
\[
 P_{\rm equal}\le f\left[t^2+t(A_0-t)\frac{8-9t}{9/k-1}\right]
 =\frac{9(k-1)^2}{4k^4}\left[q+\frac{9(k-1)}{9-k}q(1-q)^2\right],
 \quad q=t/A_0.
\]
For \(0\le q\le1\), \(q+4q(1-q)^2\le1\) and \(q(1-q)^2\le4/27\). Hence replace the bracket by \(1+(4/27)\max\{0,9(k-1)/(9-k)-4\}\). The prefactor decreases and this new bracket increases weakly. Using left and right endpoints respectively on 250 intervals of length \(1/100\) gives at most \(1/9\), strictly below for \(k>3\). The rational loop is in bounds.py. At \(k=3\) the original coefficient is 3, so equality requires \(q=1\). The second program checks the original polynomial after clearing the positive denominator by Bernstein coefficients on 80 rectangles.

For \(k\ge11/2\) the same fixed-product argument as in Section 5 on all four eigenvalues bounds \(P_{\rm equal}\) by the maximum over \(n=1,2,3,4\) of
\[
 \frac9{4k^2} n\left(1-(27/k^4)^{1/n}\right)^2.
\]
Each decreases there, since at the endpoint \((27/k^4)^{1/n}<n/(n+4)\). The four endpoint bounds are strictly below \(1/9\), checked by rational lower brackets for the roots in both programs.

At equality \(k=3\) gives \(\det G=1/3\). By (2) the spectrum is \(1/3,1,1,1\), and \(t=2/3=\mathrm{tr}D\) leaves no occupied input weight for any other measured row.

## 7. Attainment

Let V be the normalized four-by-four Walsh matrix with constant first row, and O the direct sum of two normalized two-by-two Walsh matrices. Use
\[
 A=O\,\mathrm{diag}(1/\sqrt3,1,i,1)\,V,\qquad x=(1,1,1,1)/\sqrt6.
\]
This is an isometry. M has all off-diagonal entries \(1/3\). Conjugating by the real V gives diagonal \(1,-1/3,-1/3,-1/3\). The ordinary transpose in Q makes its two blocks off-diagonal exchanges of size \(1/3\), an eligible pairing after a rail swap. The probability is \(1/9\). The [exact circuit](submission/circuit.json) uses the real root \(\sqrt2+\sqrt3\) in \([3,4]\). The official checker evaluates only this example. It does not check either pooled bound.

The five-mode probability is known, including [Fldzhyan, Saygin and Kulik](https://arxiv.org/abs/2105.06306). For comparison with earlier mathematical and project results, including the single-event bound, see [review.md](review.md). The step in Section 6 using a rescaled reflection is special to a row of equal moduli. Replacing it with the same reflection for an arbitrary successful row would leave a gap.
