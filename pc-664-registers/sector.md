# PC-664 · Why no second history fits in the sector

Denis Titov · Supplement to [#12146](https://github.com/OpenRSI-Foundation/physics-commons/issues/12146), [§§2–3 of the submitted proof](https://github.com/DTitovAI/physics-commons-research/blob/b1cbb8e93f129cc2c59591ecb67dc4cd865d0a16/pc-664-registers/proof.md).

**Scope.** One head, one delimiter of each kind, one incompatible bond. The density of heads tends to zero. There are nonthermal eigenstates outside this sector. This argument concerns the written charge-resolved existence alternative, with no assertion for the Ising formal target. It checks the transitivity input to the eigenvector proof. The phases and reduced-state estimate are still needed.

## 1. Independent counts

Put $n=L-3$. Root a word at S, so it ends in E. Indeed the bad edge out of E and the bad edge entering S must be the same edge. Give an ordinary letter of weight zero a factor $x$ and one of weight one a factor $y$. The two delimiters and the unique head have factor one. Write

$$
A=(1-x)^{-1},\quad B=(1-y)^{-1},\quad W=(1-x-y)^{-1},\quad Q=(1-2x-2y)^{-1},
\quad R=AB(A+B-1),\quad H=R+(1+y)A^2B^2 .
$$

Counting all paths in the compatibility table by the head, with **no reachability condition**, gives the following generating functions. A coefficient $[x^{n-w}y^w]$ counts oriented words at weight $w$.

| Heads | Number series | Reason |
|---|---|---|
| F, G | $2Q^2$ | arbitrary data on both sides |
| C, R | $2WQ$ | P letters on the left, data on the right |
| U, V | $2W^2$ | P letters on the left, J letters on the right |
| a, b together and f, g together | $2ABW$ | a sorted prefix and an arbitrary J suffix, in two bit orders |
| k0, k1 | $R$ | one cut of a sorted word |
| h0, h1 | $R(1+xyW)$ | a cut of a sorted word with an optional pivot and suffix |
| r, m | $(1+y)A^2B^2(1+xyW)$ | two sorted parts, with an extra weight-one M exactly for m |

For k and h, the left side determines the index. A final B forces index one, in which case the right part may not restart with zero. Thus a sorted word of length $p$ has exactly $p+1$ cuts, even at either constant word. For r and m the two parts are independently sorted in opposite orders. Only a pivot permits a trailing string of J letters in the last two rows. These facts follow directly from the two-site table, independently of the rules.

Now count the **duration** of one tour from an entry with the smallest outer word of weight $w$ and inner register zero to the same entry translated left once. Count start configurations of steps, excluding the final endpoint. The forward moves of §3 are unique on these itineraries. Each rule contains the single head. At the pivot and on a retreat the two h choices are distinguished by the letter left of the new head. At an L removal and at the end of the r pass the surviving choice is determined by whether an L remains. The guard includes the two exterior edges, including at the seam. For a check beyond the itineraries see [the finite window test](https://github.com/DTitovAI/physics-commons-research/blob/b1cbb8e93f129cc2c59591ecb67dc4cd865d0a16/pc-664-registers/stars.py) and the [audit, §3](https://github.com/DTitovAI/physics-commons-research/blob/b1cbb8e93f129cc2c59591ecb67dc4cd865d0a16/pc-664-registers/audit.md).

* The main scans take $2(n+1)$ steps per inner word. For the C scan, summing the visit at depth $j$ over all inner inputs gives $2^{n-j}$ visits. For R the same count uses the number of trailing zeros in the output. Carry overflow replaces the depth-$n$ turn by the two conversion scans and the outer update. R at depth $n$ is counted at the resulting zero inner word. U and V each take $n+1$ steps per outer word. Summing over outer words gives $2Q^2+2WQ+2W^2$.
* Put $p=u+v$. The sorted prefix left for the h scan has $u$ zeros and $v$ ones. The h scan takes $p+1$ steps. Each of $v$ marked ones entails $u+1$ r steps and $u+1$ m steps, followed after all ones by $u+1$ r steps. Hence the h, r and m cost is $p+1+(2v+1)(u+1)$, with generating function $H$.
* At wrap, the outer input is $0^u1^v$. The initial scan, k scan and final conversion each take $p+1$ steps. With a pivot the input is $0^u1^{v+1}0q$. The initial and final scans each take $p+2$ steps and there is no k scan. The extra two bits and arbitrary suffix give factor $xyW$.

The outer duration series is consequently
$$
3R+H+xyW\,[2(R+AB)+H].
$$
This equals the sum of the last four rows, $2ABW+R+H(1+xyW)$, since
$R(1+xyW)+xyWAB=ABW$. This is an identity of formal series, including the extreme weights.

## 2. From duration to exhaustion

At each entry the inner integer increases by one until overflow. At overflow the outer integer moves to its cyclic successor of weight $w$ by §3, equation (3). Exactly the last outer word causes a seam shift. Consequently the first return to the same entry **on labelled sites** takes $L$ tours. This also holds when $w=0$ or $w=n$. No intermediate state can repeat before that return. Such a repetition in a deterministic trajectory returning to its start would give an earlier return to the start by following the remaining steps. The unique S gives exactly $L$ distinct translations of each rooted word. The equality of the two counts therefore leaves zero words for any other history. Agreement at a fixed origin without checking the unit shift would be insufficient.

## 3. Exact computational cross-check

Run `python3 -IB exhaustion.py /path/to/proof.md` with the pinned proof linked above. The script reads the adjacency table of §2 and propagates counts without using the scan grammar. Separately, it adds the step costs. In $x=z,\ y=zt$ these two series are rational over $\mathbb Q(t)$.

There are 17 ordinary symbols. On either side of a specified head the series has a denominator dividing $\det(I-zT)$ for the weighted ordinary transition matrix $T$, with the power of $z$ factored out. This follows by summing paths as a direct edge or a first ordinary vertex followed by $(I-zT)^{-1}$ and an exit. Both numerator and denominator have degree at most 17 in $z$. Thus the whole table has degree bounds 34 and 34, even after summing over heads with the common denominator. The duration formula has bounds 8 and 8 after clearing $A^2B^2W^2Q^2$ as common fraction factors. The cross-multiplied difference has degree at most 42. Both denominators have constant term one, so testing all coefficients at degrees 0 through 42, including all weights, suffices. Low degrees here are formal counts, not claims about short rings.

The [run](exhaustion.txt) matched all 946 coefficients. Removing one tick per pivot already fails at $n=2,w=1$. The seam test illustrates a separate failure mode. The unit shift for all lengths follows from the two delimiter rules, not finite simulation.

This is an internal mathematical check. It uses the same local rule as the submission and a different way of ruling out extra cycles. The generating-function proof needs no numerical computation.
