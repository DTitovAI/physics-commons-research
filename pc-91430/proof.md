# A certified interval of late corners for a common end force

Denis Titov · PC-91430 · Partial result

## 1. Range

Take the simultaneous two-rod control problem and cost of [PC-91430](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91430). Set
$$
 \alpha=A/B,\qquad k=\lfloor 1/\alpha\rfloor,\qquad
 \gamma=1/\alpha-k .
$$
Write $G_{32}(\gamma)$ for the largest circular spacing of the **33** points $\{j\gamma\bmod 1:0\le j\le32\}$, including the gap back to zero.

**Theorem (computer assisted).** For every irrational $\alpha\in(0,1)$, every $d=mA+nB$ with arbitrary signed integer indices satisfying
$$
 2B-A\ \le\ d\ <\ 2B-A G_{32}(\gamma) \tag{1}
$$
has unequal one-sided cost derivatives. The proof uses the accompanying exact [integer and rational certificate](check.py).

The interval has positive length for every such ratio. It contains a dense set of combinations with unbounded indices. For example, for $\alpha=(\sqrt5-1)/2$ one has $\gamma=\alpha$. The upper endpoint is about $1.96556 B$, compared with the lower endpoint about $1.38197 B$. These rounded numbers illustrate (1) only. The endpoint at equality on the right and later times are outside this claim. No assertion about all later combinations follows by holding the computation order fixed.

The [original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/14120) and [Zhang and Cui's note](https://github.com/DelicateNorman/common-force-rods/blob/8bec70b80c0f3aaca8d736f57cf94e2498de1f4c/proof.pdf) cover the full band $B\le d<2B-A$, two families with an index $-1$ and sufficiently late nonnegative pairs, among other results. In their full band consecutive double columns never wrap internally. Here there can be many such wraps. We reduce all possible patterns to a finite set **independent of the integer $k$**, and include the effect of both infinite tails.

## 2. Column description

Use the original note, §§3–4, in particular (3), (4), (7). Its reduction makes the desired statement equivalent to the nonzero corner-to-corner entry of the inverse of the following strictly positive bounded operator. In units of $B$ retain the sites $(i,j)\in\mathbb Z^2$ with $0\le i\alpha+j\le d/B$, compressing the product of the two one-dimensional tridiagonal stencils $(-1,2,-1)$ by zero extension. The marked sites are $(0,0)$ and $(m,n)$. All eliminations below are in this positive operator. Coercivity also follows by telescoping the two first differences on the bounded-width strip as in the original (4).

Put $e=d/B-1=1-\alpha+\alpha\beta$. Thus (1) is $0\le\beta<1-G_{32}$. Column $i$ contains the site of height $x_i=\{i\alpha\}$ and, for $x_i\le e$, a second one at $x_i+1$. Call these columns single and double, respectively, with lower component first. Consecutive singles in the list of all singles bound a cell, possibly with no intervening doubles. Singles recur in both directions with bounded gaps for fixed parameters by irrational rotation and compactness. A step wraps if $x_i+\alpha\ge1$.

A single always steps by a wrap, and a wrap out of a double lands in a double. An **internal wrap** goes from a double to a double. Its landing has $x=\alpha y$ with $0\le y\le\beta$. Conversely every such landing is an internal wrap. At the next wrap the normalized landing is $\{y-\gamma\}$, after $k$ columns if $y\ge\gamma$, and $k+1$ otherwise. Indeed the starting height $\alpha y$ advances until it reaches one. Successive internal wraps in one cell therefore correspond exactly to a string of visits to $[0,\beta]$ by this rotation. Between landings the heights increase until the next departure. A departure for a landing $y'$ is at $1-\alpha+\alpha y'$, so a landing outside the interval necessarily has a preceding single.

No cell has 33 internal wraps. Otherwise a translate of the 33 points in §1 (up to reversal) would fit in a closed arc of length $\beta$, leaving a gap at least $1-\beta>G_{32}$. Suppose there are $l\ge1$ internal wraps. Before the first landing $y$ the previous normalized landing is $\{y+\gamma\}>\beta$. Therefore $y+\gamma<1$ and the first stretch of doubles before the internal step has length $k$. Similarly the last stretch has length $k$, because $\{y_{\rm last}-\gamma\}>\beta$ implies $y_{\rm last}<\gamma$. Thus the lengths of successive stretches with no internal step inside a stretch are
$$
 (k,\ k+w_1,\ldots,k+w_{l-1},\ k),\qquad
 w_i=\mathbf1_{\{y_{i+1}>y_i\}} . \tag{2}
$$
For zero internal wraps the length is $k-1$ or $k$, by taking the number of steps between two successive landings outside the gate and subtracting the intervening single. This includes direct single-single steps.

**Enumeration.** Subtract the smallest of the $l$ landing values from every one of them and from the exterior two landings. The latter are strictly larger than all the internal ones. This operation preserves the circular recurrence and all comparisons, without crossing zero. In zero-based indices, if the minimum is at $j$, the shifted values are $\{(j-i)\gamma\}$ for $i=-1,\ldots,l$. Their order is fixed between successive rationals with denominator at most $l+1$, by considering all differences of indices. The function 'patterns' takes a mediant in each of these intervals, tries all $j$, checks the exterior comparisons and retains $(w,j)$. This covers every cell. If the cell contains the height-zero mark then the marked site is the **lower** site at the landing $j$ itself. The upper mark is the reflected image under $(i,j')\mapsto(m-i,n-j')$. Reflection reverses the column order, preserves singles and swaps upper and lower in doubles. If both marks are in the same cell, its word is palindromic and the second mark is the **upper** site at the departure of wrap $l-1-j$.

## 3. Exact response of a cell

Split the diagonal four of each single equally between its two neighboring cells. Write
$$
 H=\begin{pmatrix}2&-1\\-1&2\end{pmatrix},\qquad
 W=\begin{pmatrix}-1&2\\0&-1\end{pmatrix}.
$$
The double diagonal is $2H$. The off-block from a double to the next is $-H$ on a nonwrap, $-W$ on a wrap, directly from the product stencil. At the ends of a nonempty cell the couplings into the doubles are $-H e_2$ on the left and $-H e_1$ on the right. For adjacent singles the link is $+1$. The cell energy is a sum of squared differences of neighboring column vectors in the vertical tridiagonal inner product, with zeros in all missing vertical slots. This follows by expanding the horizontal first difference. It is positive definite since constant vectors in the original vertical indices would have to be supported on both end singles, whose vertical indices differ by at least one.

Eliminate the doubles, obtaining a two-end stiffness matrix
$E=\left(\begin{smallmatrix}a&b_*\\ b_*&c\end{smallmatrix}\right)$
on boundary values $L,R$. For a cell with no internal wrap and $h$ doubles it is
$$
 E=\frac1{h+1}\begin{pmatrix}2&1\\1&2\end{pmatrix}.
$$
This is interpolation of the two embedded boundary vectors, including $h=0$. In all cells $a,c\le 2/k$: pushing a unit value to zero by linear interpolation over the first $k$ steps and keeping all later sites zero costs $2/k$, and similarly at the far end.

A wing of cells starting at a single contributes a scalar stiffness $s$ with $0\le ks\le2$ by the same trial and positivity. Define it by minimizing over the remaining sites in the wing. Existence follows from coercivity on the sites with boundary fixed. Equivalently take the decreasing limit of energies with zero exterior values, by density. With $x=ks$, appending one cell in front of a wing gives the map
$$
 x\longmapsto ka-\frac{(kb_*)^2}{kc+x}. \tag{3}
$$
The reverse orientation is included by reversing the word and swapping the two rows within a double. These maps are increasing, so compositions give certified intervals from their endpoint values.

### Transfer rows

For $l\ge1$ solve from left to right with initial double $(a_0,b_0)$ and virtual previous value $(0,L)$. Allow a scalar force $F$ at the lower marked landing. All carried quantities are linear forms in $(a_0,b_0,L,F)$. For a stretch of length $h$ write $A$ for the first vector and $C$ for the effective previous one. If the first site is loaded, add $H^{-1}e_1 F=(2,1)^T F/3$ to $C$. Linear interpolation in the homogeneous recurrence then gives the last vector and virtual next vector
$$
 U=hA+(1-h)C,\qquad X=(h+1)A-hC .
$$
At an internal wrap the next pair is
$$
 A_{\rm new}=W^{-1}HX,\qquad C_{\rm new}=H^{-1}W^T U.
$$
Indeed the last equation of the stretch replaces $H X$ by $W A_{\rm new}$, and the next equation has incoming term $W^T U$. The code scales both moving vectors by a further factor three on each wrap. At wrap count $i$ the added force term in the scaled $C$ is $3^{i-1}(2,1)^T F$. Marks always have $i\ge1$.

At the end impose $X=(R,0)$, writing $Z$ for the second component to be set to zero. The two outward forces are $f=2L+a_0-2b_0$ and $g=2R-2U_1+U_2$. Write $p$ for the lower marked value and $o$ for the reflected upper probe. The code returns rows $L,R,Z,f,g,p,o$, where $R,Z,g$ are scaled by $3^l$, and $p,o$ by nonzero powers of three. The left rows are unscaled. Without load, the independent data $L,Z,R$ determine the three initial unknowns, since the homogeneous Dirichlet problem for the interior is invertible. Thus boundary coefficients can be read by row replacement. In particular the unscaled $b_*$ is $3^l\det(L,Z,f)/\det(L,Z,R)$ in the stored rows, also equal to $\det(g,Z,R)/(3^l\det(L,Z,R))$.

## 4. Which determinants have to stay nonzero?

All three-row determinants below omit the force column. Nonzero factors from row scalings are irrelevant.

* **Every link.** $\det(R,Z,f)\ne0$ says $b_*\ne0$. This covers cells between the two marks as well as those containing them.
* **A mark in a cell by itself.** When looking right, attach the left wing, impose $Z=0$, $kf+xL=0$ and fix $R=1$ in physical units. The lower mark then has nonzero response exactly when $\det(p,Z,kf+xL)\ne0$. Looking left use $\det(p,Z,kg+xR)$. The unknown wing can differ for the two tests. Invertibility for fixed port follows from positive energy.
* **Two marks in one cell.** The two wings have equal stiffness by reflection. With force now an unknown, test
  $$
   \det(kf+xL,\ Z,\ kg+xR,\ o)\ne0
  $$
  on all four columns. Prescribing $F=1$ would replace the last row by the force row, giving an invertible problem by positivity. Thus the test expresses exactly that the upper mark responds to the lower force. The common stiffness is essential in this test.

For distinct marked cells, retain the single at the inner end of each marked cell and all intervening singles. The response at the first mark to a force at the second is the product of the two one-mark responses to unit inner port values and the inverse entry between the ports in the resulting finite tridiagonal system. This follows by block inversion, since the two eliminated regions have no common variables and each attaches at one port. The ports can coincide, in which case the middle factor is a positive scalar inverse. Otherwise its cofactor is, up to sign, the product of the intervening links, and the determinant is positive. Reflection supplies the second one-mark test. These arguments explain why testing the links alone would be insufficient.

## 5. Finite verification for all positive integral k

The [checker](check.py) uses only Python integers and fractions. With $w,j$ fixed, each moving entry has degree at most $l+1$ in $k$ by (2) and the linear transfer. Each tested polynomial, including either one or two scaled force conditions, has degree at most $4(l+1)+2$. This bound is independent of the deadline indices.

* For fixed $k$ the one-wing tests are linear in $x$ and the reflected test is quadratic. Test signs of Bernstein coefficients on $[0,2]$. For the quadratic the middle ordinate is stored doubled, by multilinearity in the two varying rows. At $x$ the polynomial is proportional to $v_0(2-x)^2+v_1(2-x)x+v_2x^2$ with those stored values. On a subinterval with endpoints $a',b'$ use the two values and $4v((a'+b')/2)-v(a')-v(b')$, the doubled middle ordinate.
* To verify the unbounded integer range, take one more sample than the degree bound starting at an integer $K$. Each polynomial is exactly its Newton expansion in $\binom{k-K}i$ with coefficients given by initial forward differences. If the constant is nonzero and all differences have its weak sign then the sign persists at every integer $k\ge K$. Require this separately for all columns, and matching strict signs for the ordinates of each test at $K$. Smaller positive integers are tested individually.
* In the few small-$k$ cases where a common sign on $[0,2]$ fails, 'search' substitutes all possible first cells via (3), then refines undecided branches by a further cell. Even incompatible sequences of cells are permitted, enlarging the cover. Endpoints are exact fractions. The recursion fails the check if a needed certificate is missing.

Run the code with assertions enabled. The [output](check.txt) gives 343 marked patterns through 32 internal wraps, maximum Newton start 9, 2198 smaller-integer cases and 36 refinements, using at most two cells of a wing. No assertion relies on a floating-point threshold. This proves (1) by the reduction in §2.

The proof handles a continuum of ratios but uses a finite upper bound on the number of internal wraps. As $d$ approaches $2B$ from below this bound need not hold, and for $d\ge2B$ there need not be any single columns. The argument gives neither a counterexample nor a proof for the entire late range.
