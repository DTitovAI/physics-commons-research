# A fast separation certificate for the two rigidity theorems

This supplement supplies the missing standalone input to [Theorems 1 and 2](proof.md). For ten unit vectors in three dimensions, write $t_{ij}=x_i\cdot x_j$, $f(t)=(2-2t)^{-1/2}$ and $E=\sum_{i<j} f(t_{ij})$. We prove

$$
E\le 32.716949460148\quad\Longrightarrow\quad \max_{i<j}t_{ij}<59/100.
$$

In particular every distance exceeds $\sqrt{0.82}>0.90$. With antipodal poles we have $|z_i|<0.59<3/5$. The proof needs no symmetry, prescribed pair or stationarity.

Run the following from this directory with Python 3.9+ and NumPy, with assertions enabled.

    python3 -B separation.py
    python3 -B separation_audit.py

The first command is sufficient. It reads only the first three ten-point pieces of the original [input](submission/proof.json) for its inequalities. All other pieces can be deleted from a copy, keeping the JSON wrapper and the N=10 entry. No project checker, fitting software, network connection or proof deposit is needed. [Local output](separation-run.txt) includes the optional second command. This is a short check for the spacing used in the two theorems. It does not validate the stronger 0.52 exclusion, the 32.71588 general lower bound or the entire benchmark submission.

## Two pair inequalities

A pair at $t\ge0.999$ contributes at least $\sqrt{500}$, and the other 44 contribute at least 22 together. This already exceeds the ceiling. For each next step assume all $t\le\beta$, and suppose at least one pair has $t\ge a$. The first two $(\beta,a)$ are $(0.999,0.80)$ and $(0.80,0.68)$. Set

$$
b(t)=g+\sum_{\ell\ge1} A_\ell(P_\ell(t)+1/9)
       +\mu({\bf1}_{t\ge a}-1/45).
$$

The coefficients are `g`, `lp` (starting at degree one) and `mu_high`. The Legendre polynomials are normalized by $P_\ell(1)=1$. The spherical harmonic addition formula gives $\sum_{i,j}P_\ell(t_{ij})\ge0$, hence $\sum_{i<j}(P_\ell(t_{ij})+1/9)\ge0$. With $A_\ell,\mu\ge0$, summing $f\ge b$ gives $E\ge45g$. The two rational values are 32.7236994 and 32.71799999997. The code proves $1-(2-2t)b(t)^2\ge0$ separately on each side of the jump, including both limits at the shared endpoint. Both possibilities contradict the energy ceiling.

## The third inequality

Suppose all pair inner products are at most $0.68$ and at least one is at least $0.59$. For three pair products $u,v,t$, with $u,v$ incident to the first vertex, put

$$
q_0=1,\quad q_1=t-uv,\quad
q_{k+1}=2q_1q_k-(1-u^2)(1-v^2)q_{k-1},
\qquad W(u,v;t)=\sum_{k=0}^6 q_k\sum_{i,j=0}^{6-k} F^k_{ij}u^iv^j.
$$

The script checks each rational symmetric block by exact Schur complements, requiring a zero row at any zero pivot. For a fixed first vector, let the projected remaining vectors in the perpendicular plane have complex coordinates $w_j$. Include every label, even the first. Then $q_k=\mathrm{Re}((w_j\overline{w_l})^k)$ for the pair $j,l$, by the recurrence. At $k=0$ take the value 1. Thus summing each block over $j,l$ gives a nonnegative Hermitian quadratic form in the moments $\sum_j t_{ij}^p w_j^k$ of the fixed pole $i$. In particular the sum of $W$ over all ordered triples, including repetitions, is nonnegative.

For one unordered triple of distinct labels define

$$
Q=\sum_{\mathrm{three\ pivots}}W(u,v;t)
 +\frac18\sum_{s\in(u,v,t)}[2W(1,s;s)+W(s,s;1)]
 +\frac1{24}W(1,1;1).
$$

The sum over the three entries counts multiplicity. Twice the sum of $Q$ over the 120 triples equals the preceding ordered sum. Indeed each pair lies in eight triples, the terms with two equal labels occur in the six orderings for that pair, and there are ten all-equal triples. Hence $\sum Q\ge0$.

Write $c$ for the number of edges in this triple at least $0.59$. The verified polynomial comparison on feasible triples is

$$
f(u)+f(v)+f(t)\ \ge\ 3g+Q+\mu(c-1/15).
$$

Here the pair coefficients vanish. At least one such edge gives $\sum c\ge8=120/15$. Summing yields $8E\ge360g$, hence $E\ge32.71699999998$, a contradiction. This proves the claimed strict separation.

## Finite checks and rounding

The verifier uses the nonnegative Bernstein basis, whose elements sum to one. For degree $d$ on $[a,b]$, the control at index $i$ for $x^j$ is
$\sum_{k=0}^{\min(i,j)}\binom{i}{k}\binom{j}{k}(b-a)^ka^{j-k}/\binom{d}{k}$, by expanding $x=a+(b-a)y$. Pair checks use rational coefficients throughout. For triples, the symmetric polynomial has degree at most 12 in each variable. Order the coordinates and cover the four possible high-edge counts using closed intervals $[-1,0.59]$ and $[0.59,0.68]$. Both assignments at a boundary are covered.

The tensor transform uses arbitrary-size integers, then rounds controls upward in units of $2^{-42}$. Midpoint de Casteljau subdivision rounds every average upward. For the lower side use the tangent
$(2-3m+x)/(2-2m)^{3/2}$ to the convex $f$ at each interval midpoint $m$. Its degree-12 controls are its values at the equally spaced nodes. The numerators are checked positive. The integer square root of the floored squared scaled value rounds each control downward. All initial rounded controls and each tangent control are checked smaller in absolute value than $2^{58}$, so midpoint additions and three-term sums fit signed 64-bit integers. The comparison is coefficient by coefficient. The script bisects a longest side, requiring an exactly representable midpoint.

Every feasible triple has $\Delta=1+2uvt-u^2-v^2-t^2\ge0$. Boxes inconsistent with the ordering can be dropped. For the determinant test, an interior stationary point in $(-1,1)^3$ requires all coordinates zero. In the relative interior of a face with fixed $|t|<1$, stationarity requires $u=v=0$. The code keeps any box with two intervals containing zero. On a face with $t=\pm1$, a nonnegative value requires $u=\pm v$, a line meeting an edge of the face if it meets the rectangle. On an edge, the maximizing free coordinate is the product of the two fixed coordinates clipped to its interval. An interior edge maximum is always nonnegative. The remaining comparisons use exact integer endpoint values.

The optional audit changes the determinant exclusion to a tensor Bernstein test of degree two in each variable. It also compares the polynomial with direct complex-power evaluation at 22 rational triples. The audit shares the subdivision engine. Both runs certify 4,225 terminal boxes, discard 1,305 boxes and reach depth 22. These are local computations. The analytical arguments in the main paper still require review.
