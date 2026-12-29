# A model with a pole and an equator on each side, stable under angular perturbations

## 1. Statement

**Theorem 2.** Let $|\psi\rangle=(2|00\rangle+|11\rangle)/\sqrt5$. Reflect the second coordinate on Bob's side as in [Theorem 1](proof.md). Use the following list of unit centers on each side.
$$
 \mathcal V=\tfrac15\{(0,0,5),(5,0,0),(0,5,0),(3,0,4),(0,3,4),(-3,0,4),(0,-3,4),(4,0,3)\}.
$$
At $\eta=2/3$ the full outcome table is local for any menus in which each axis lies within **chord distance $1/2500$** of some listed center. Local sign swaps are allowed. Each center may be used arbitrarily often with different displacements. Both sides may be varied simultaneously. The same conclusion holds for binary effects with these eigenaxes by the local processing in Theorem 1, and at $33/50$ by independently retaining $99/100$ of each side's clicks.

This is a fixed-state result. These centers include the inclinations obstructing the particular mixture in §8 of the main proof.

## 2. An exact finite decomposition with room to move

Use $c=3/5$, $T=\operatorname{diag}(4/5,4/5,1)$ and $e=(0,0,1)$. Now $a,b$ are unit vectors, $i,j=\pm1$ are signs, and we work in actual probability units at $2/3$. We need
$$
 P_{ij}(a,b)=(1+i c a_z+j c b_z+ij\,a\cdot T b)/9,\qquad
 p_i(a)=(1+i c a_z)/3,\qquad p_j(b)=(1+j c b_z)/3 .
$$
The marginals, joint clicks and total probability determine all nine entries. At the centers these entries are multiples of $1/1125$.

First, [mixed8.json](mixed8.json) with [mixed_check.py](mixed_check.py) gives a direct model for the centers. For the extension use a **different** decomposition [reserve5000.json](reserve5000.json). Each record $(w,f,g)$ denotes assignments $(f,g)$ and $(g,f)$, each with mass $w/D$ for the file's denominator $D$. Outcome 0 in the assignments denotes erasure.

Set $\tau=1/5000$, $\varepsilon=2\tau$. [reserve_check.py](reserve_check.py) verifies by integer summation that this second file has positive weights of total mass $1-504\tau$. The following additional assignments restore the exact central distribution.

* For every strictly positive central joint click $(m,n,i,j)$ use mass $\tau$ returning $i$ only on center $m$ at Alice and $j$ only on center $n$ at Bob. Each arm erases on every other input. There are 252 such cells.
* For each of the four choices of arm and sign use mass $13\tau$ always giving that sign on that arm, erasing at the other.
* Give $200\tau$ to silence on both arms.

For clarity, the checker forms effects multiplied by 15. For $(x,y,z)/5$ Alice's diagonal entries become $5\pm iz$ where $i\in\{+1,-1\}$ is the outcome sign, and her upper off-diagonal is $i(x-\mathrm{i}y)$ with $\mathrm{i}^2=-1$. Bob conjugates this rule. For erasure the scaled effect is $5I$. With $(2,0,0,1)$ as the unnormalized state the resulting scalar is $1125$ times the probability. The sums are compared on every pair of inputs and every outcome, including four exact zeros. Search scripts are optional and are unnecessary for checking these identities.

Keep the submeasure of mass $1-504\tau$ fixed, using only the local center index for its response. Replace the additional assignments as follows.

## 3. Positive central cells

Fix $(m,n,i,j)$ at centers $a_0,b_0$. The blocks for this cell answer only in their respective local groups. Neither arm tests membership on the other arm. Write $\Delta a=a-a_0$, $\Delta b=b-b_0$. We have
$$
 P_{ij}(a,b)-P_{ij}(a_0,b_0)=U+V+\sum_{k=1}^3C_k\Delta a_k\Delta b_k,
$$
where
$$
 U=(ic e+ij T b_0)\cdot\Delta a/9,\quad
 V=(jc e+ij T a_0)\cdot\Delta b/9,\quad C_k=ij T_{kk}/9 .
$$
Then $|U|,|V|\le l=(1+c)\varepsilon/9$. Put $w_k=|C_k|\varepsilon^2$, $W=\sum_k w_k\le\varepsilon^2/3$.

Replace the central mass $\tau$ by these blocks with the designated signs. If an arm does not give its sign, it erases. Conditional coins are private and independent.

1. Mass $\tau-2l-W\ge0$ always gives both signs within the respective groups.
2. In mass $2l$ Alice gives her sign with probability $(l+U)/(2l)$ and Bob always answers. Use another block of mass $2l$ with interchanged roles and probability $(l+V)/(2l)$.
3. For each coordinate and each $r=\pm1$ use mass $2w_k$. The respective answer probabilities are $(1+r\Delta a_k/\varepsilon)/2$ and $(1+r\operatorname{sgn}(C_k)\Delta b_k/\varepsilon)/2$.

The last two blocks for coordinate $k$ contribute $w_k+C_k\Delta a_k\Delta b_k$ to the coincidence. Thus the new joint contribution is $\tau+P_{ij}(a,b)-P_{ij}(a_0,b_0)$. The increases in total mass and in the two conclusive marginals are $2l+3W$, $l+U+W$ and $l+V+W$. All three are between zero and $0.72\tau$.

## 4. The four exact zeros

There is no constant term to borrow in a zero cell. Put
$$
 r(a)=\frac{ce+iT a}{1+i c a_z},\qquad
 P_{ij}(a,b)=\frac{1+i c a_z}{18}\|r(a)+j b\|^2.
$$
Indeed $T^2=(1-c^2)I+c^2ee^\top$ implies $\|r(a)\|=1$. At a zero, $r(a_0)=-j b_0$. In $r(a)-r(a_0)$ the numerator after subtraction is $iT\Delta a-i c\Delta a_z r(a_0)$. Hence the norm of the change is at most $4\varepsilon$.

Set $d=4\varepsilon$, $x_k=(r(a)-r(a_0))_k$ and $y_k=-j\Delta b_k$. For $|x|,|y|\le d$, a triangle of area $(x-y)^2/2$ gives
$$
 (x-y)^2=2\int_{-d\le u<v\le d}
 [\mathbf{1}_{x\le u}\mathbf{1}_{y\ge v}+\mathbf{1}_{y\le u}\mathbf{1}_{x\ge v}]\,du\,dv .
$$
For each coordinate and each of these two products use uniform common thresholds on the full domain $-d\le u<v\le d$ of area $2d^2$ and mass $4d^2(1+c)/18$. Each side makes its own comparison within its group. Alice additionally retains her response with probability $(1+i c a_z)/(1+c)$. This gives the exact joint probability. The entire cost per zero cell, and hence the contribution to each marginal, is at most $24d^2(1+c)/18\le0.028\tau$.

## 5. Setting-independent normalization

For a given side, local group and sign there are 16 cells, one for each opposite group and sign. The aggregate increase $q$ in the corresponding marginal uses only the local input and the fixed centers. It satisfies $0\le q\le16\cdot0.72\tau$. The desired marginal change $\Delta p$ satisfies $|\Delta p|\le c\varepsilon/3=0.4\tau$. Hence the required one-arm mass for that sign is
$$
 13\tau+\Delta p-q\in[1.08\tau,13.4\tau].
$$
Use one fixed block of mass $13.4\tau$ per arm and sign. Return that sign with probability equal to the required mass divided by the block mass, erasing otherwise.

Total extra cost in units of $\tau$ is at most $252\cdot0.72+4\cdot0.028+4\cdot0.4=183.152<200$. Allocate the unused mass to double erasure. All common weights are set before knowing the inputs. The corrected joint clicks and marginals now determine precisely the required table.

As a diagnostic, [caps_test.py](caps_test.py) takes a center and a rationally rotated point in each group on each side. It integrates the threshold areas exactly and checks all $16\cdot16\cdot9=2304$ entries. The proof for continuous caps is the construction above.
