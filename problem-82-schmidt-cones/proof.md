# A sharp neighborhood of the Schmidt axes for lossy two-qubit Bell tests

Denis Titov · Independent researcher

## Statements

Use Schmidt bases so that the state is $(|00\rangle+q|11\rangle)/\sqrt{1+q^2}$ for $0\le q\le1$. At degeneracy choose one such pair of bases. After individual output swaps, write each plus vector as $(z|0\rangle+|1\rangle)/\sqrt{1+|z|^2}$ on Alice's side and similarly with $w$ for Bob. A slope bound $d$ corresponds to an unoriented Bloch-axis tilt of at most $2\arctan d$ from the local Schmidt axis. The phases are arbitrary. A detector independently erases the ideal binary outcome with probability $1-\eta$. Every erasure is retained.

**Theorem 1.** Fix $n\ge8$ and allow up to $n$ binary measurements per arm. If all slopes on both arms have modulus at most $1/(9n)$, the full distribution is local at $\eta=2/3$ for every $q$. The infimum efficiency for a violation within this family, allowing $q$ to vary, is exactly $2/3$. This remains the infimum on every smaller positive cone. In particular, for eight settings the proof works on the whole closed cone of slope $1/72$.

**Theorem 2.** For up to eight settings per arm, all slopes of modulus at most $3/100$ give local tables at $\eta=200/303>33/50$, again for every $q$. The second theorem is a sufficient test at a larger angle.

Binary POVMs with eigenaxes in the specified cones are included. Diagonalize the effect, then perform the local stochastic relabeling specified by its eigenvalues on clicks only. Trivial effects need no particular axis. Lower efficiencies follow by further independent erasures. Mixtures are covered whenever the same measurements on each component satisfy a stated sufficient condition in that component's Schmidt bases.

This is a restricted exclusion for [Problem 82](https://openrsi.foundation/openrsi-physics/#task-frontier-eberhard-qubit). The cone is imposed on both parties and the axes can depend on $q$ at unrelated rates. See [prior work](sources.md).

## Accounting for all nine entries

The product state at $q=0$ is local immediately. For $q>0$ use units

$$
 c=\frac{\eta^2 q^2}{1+q^2},\quad b=\frac{1-\eta}{\eta},\quad s=1-\eta,\quad
 h_i=\frac1{1+|z_i|^2},\quad t_i=\frac{|z_i|}{q},\quad M_i=h_i(1+t_i^2).
$$

Use the corresponding definitions on the other side. In units of $c$, the required plus single and three entries of its row are

$$
 (1+b)M_i,\qquad
 G_{ij}=h_i h_j|1+z_iw_j/q|^2,\qquad M_i-G_{ij},\qquad bM_i. \tag{1}
$$

This follows by projecting the state. In particular $G_{ij}\le\min(M_i,M_j)$. A block of mass $v$ specifies local responses for every input. All random choices can be made in advance, so the blocks are mixtures of deterministic response strings. An instruction conditional on the block or on an input index in the block uses shared randomness independent of the actual settings chosen in the experiment.

First build a submeasure hitting all double pluses exactly, respecting the two remaining row budgets in (1) for every plus on either side. Then fill each unspent plus single with an individual block. Only that input on its arm outputs plus, and all other inputs on that arm output minus. Each opposite setting independently uses the remaining required minus and erasure masses divided by the unspent single. They sum to one by (1). Zero blocks are skipped. This fills every entry involving a plus.

The resulting submeasure in actual probability units has mass $W\le 2n\eta(q^2+d^2)$ if each retained deterministic string has at least one plus. Strings with none can simply be discarded. If $W\le s^2$, the following completion from the construction in [#459](https://github.com/OpenRSI-Foundation/physics-commons/issues/459) applies. Inflate each retained string weight by $1/s^2$ and draw two independent flags of probability $s$, shared in advance. Keep the original string on the joint flag event. Else output minus or erasure only. On a locally flagged arm retain its old erasure bits. On an unflagged arm use erasure probability zero at an originally erased input and $s/(1-s)$ at any other input. The flag rule applies since $s\le1/2$ at both efficiencies used here. Each input erases with probability $s$ and the two erasure bits are independent across arms conditional on the string. Use the remaining probability for independent erasures with minus otherwise. Plus entries are unchanged. The two erasure marginals, joint erasure $s^2$ and normalization now determine the other four cells exactly.

## Theorem 1 for small q

Take $\eta=2/3$, $d=1/(9n)$ and $q\le 1/(4\sqrt n)$. The preceding mass bound gives

$$
 W\le \tfrac43(1/16+1/(81n))<1/9=s^2.
$$

Call an input **inner** if $t_i\le2$, and **outer** otherwise. Set

$$
 \ell=1-\frac{23}{50n},\qquad U=1+\frac{23}{50n}.
$$

Whenever at least one input is inner,

$$
 0.94\le\ell\le(1-2d)^2/(1+d^2)^2\le G_{ij}
 \le (1+2d)^2\le U\le1.06 .
$$

Indeed the lower expression is at least $1-4d-2d^2$ and $n(4d+4d^2)<23/50$. For each inner input put $U_i=\max_j G_{ij}$ over **all** opposite settings, so $\ell\le U_i\le\min(U,M_i)$. Assume nonempty menus.

### Inner rows and columns

Use two disjoint groups of blocks, called L and R. The following describes L, treating Alice as rows and Bob as columns. In L all outer columns erase. R is precisely the construction with the arms exchanged. Block masses use the units of (1).

1. On mass $\ell/2$, all rows and all inner columns output plus.
2. For each inner row $i$ use mass $(U_i-\ell)/2$. That row and all outer rows output plus, all other inner rows erase. Each inner column $j$ clicks and outputs plus with probability $(G_{ij}-\ell)/(U_i-\ell)$.
3. Each inner column $j$ has now output plus on mass $B_j=\ell/2+\sum_{i\ {\rm inner}}(G_{ij}-\ell)/2\le\ell/2+0.46\le\ell$. Top these masses up to $\ell$ on a single block of length $\max_j(\ell-B_j)$, using plus with the required fractions and erasure otherwise. All outer rows give plus and all inner rows erase. If no inner columns exist, skip this step.
4. For each inner column $j$ use a private block of mass $U_j-\ell$. Only that column gives plus and the other columns erase. Each outer row clicks with plus probability $(G_{ij}-\ell)/(U_j-\ell)$. Each inner row outputs **minus** with probability $(U_j-G_{ij})/[2(U_j-\ell)]$, erasing otherwise.

A zero denominator in a skipped zero-mass block needs no probability. In L an inner row plus has mass $U_i/2$, with double plus $G_{ij}/2$ and plus-minus $(U_i-G_{ij})/2$ against an inner column. It faces erasure against an outer column. An inner column plus has mass $U_j$. Against an inner row it sees plus on $G_{ij}/2$, minus on $(U_j-G_{ij})/2$ and erasure on $U_j/2$. Against an outer row it sees plus on $G_{ij}$ and minus on $U_j-G_{ij}$. Thus L and R together give every required double plus involving an inner setting. Each inner plus has spent $3U_i/2$, including $U_i-G_{ij}$ on opposite minus and $U_i/2$ on opposite erasure, for **every** opposite input. This fits (1).

An outer row gives plus only in L, so the mass it uses here is at most

$$
 \ell + n(U-\ell)/2+n(U-\ell) \le 2.38.
$$

This uses the bound $\ell/2$ on the length of step 3. Against an inner column the minus cost is at most $0.46$, entirely in step 2. Against outer columns it faces erasure only. The same statements hold for outer columns in R.
### Outer pairs

Use further blocks in which every setting not selected for plus outputs minus. For each outer input choose

$$
 L_i=\frac{(1-dt_i)_+^2}{(1+d^2)^2}.
$$

For an outer pair $G_{ij}\ge\max(L_i,L_j)$. Any larger floor up to one that preserves this inequality also works. Here a rectangle means selecting the indicated row set and column set for plus. For each level $r$ with uniform mass on $[0,1]$, call outer settings with $L_i\ge r$ high. Take the two rectangles

* high rows times all outer columns,
* other outer rows times high columns.

Give each its level mass and average this entire rule with its transpose. The rectangles hit the pair once exactly when at least one input is high. The cost to an input is at most $3/2$, since it occurs once as row and at most twice as column. Finish with one private rectangle per pair of mass $G_{ij}-\max(L_i,L_j)$. The added plus cost to row $i$ across all these outer blocks is at most

$$
 B(t_i)=\tfrac32+n(4dt_i+d^2t_i^2+2d^2)
 \le\tfrac32+4t_i/9+(t_i^2+2)/648 .
$$

Indeed subtract $L_i\ge1-2dt_i-2d^2$ from $(1+dt_i)^2$. For $t\ge2$,

$$
 \tfrac32+4t/9+(t^2+2)/648+1.06+0.46
 \le 0.999(1+t^2),\qquad 2.38\le0.999(1+t^2)/2 .
$$

The quadratic slack and its derivative are positive at 2 and the slack is convex. Also $h_i\ge0.999$. Against an inner column the amount used on plus and minus together is at most $1.06+0.46+B(t_i)$. Against another outer input it is at most $B(t_i)$. The erasure cost never exceeds $2.38$. Hence both budgets in (1) hold. Completing the submeasure proves this case.

## A common construction for larger q

Here use units $\eta^2/(1+q^2)$. In the order $++$, $--$ the double-click numerators including basis normalization are $h_i h_j |q+z_iw_j|^2$ and $h_i h_j |1+qz_iw_j|^2$. Each off-diagonal double click is bounded by $H=d^2(1+q)^2$. In the two larger-$q$ ranges below $q>d^2$.

For all inputs simultaneously allocate a constant $++$ block of mass $(q-d^2)^2/(1+d^2)^2$ and a constant $--$ block of mass $(1-qd^2)^2/(1+d^2)^2$. Top up the two same-sign entries by separate pair blocks. Only those two inputs click in a pair block. The top-ups per pair are bounded respectively by

$$
 D_+=4qd^2+2q^2d^2,\qquad D_-=4qd^2+2d^2,
$$

by subtracting the common lower bounds from the corresponding upper bounds. For the off-diagonal entries take each plus input in turn on each side and use one block of mass equal to its largest required opposite minus entry. This input alone clicks on its arm, while the other arm randomizes minus versus erasure at each setting to fit the entries. Consequently the single plus and minus costs per input are bounded by

$$
 q^2+nD_++H,\qquad 1+nD_-+nH.
$$

The respective budgets are at least $q^2/[\eta(1+d^2)]$ and $1/[\eta(1+d^2)]$. For Theorem 1 with $q>1/(4\sqrt n)$ we have $nd^2\le q/36$, $d^2\le q^2/36$. The costs are at most $(1+6/36+4/36)q^2$ and $1+10nd^2$, within budget. For Theorem 2 take $n=8$, $q>19/200$, $d=3/100$. Dividing the plus cost by $q^2$ gives at most

$$
 1+8(4d^2/q+2d^2)+d^2(1+1/q)^2 < 1.49 ,
$$

by substitution at the lower endpoint. The minus bound $1+80d^2$ also suffices.

To count the total mass, keep the two top-ups for **every** pair. Let $m_A,m_B$ be the nonzero menu sizes and let $M_0$ be the sum of the two common block masses in the current units. Their joint deficit is

$$
 S=1+q^2-M_0
 =1+q^2-\frac{(q-d^2)^2+(1-qd^2)^2}{(1+d^2)^2}
 =\frac{2d^2(1+q)^2}{(1+d^2)^2}.
$$

For a fixed input pair the four ideal double-click numerators sum to $1+q^2$ by normalization. Subtracting the two common contributions leaves exactly $S$ for the two private top-ups and both off-diagonal entries **together**. The cost of each off-diagonal block is a maximum bounded by the sum of its nonnegative entries. These groups partition the off-diagonal entries, one group for each plus input on each side. Thus the mass of the constructed blocks is at most $M_0+m_A m_B S$ in these units. Using $(1+q)^2\le2(1+q^2)$, their physical mass $W$ satisfies

$$
 W\le \eta^2\left(1+\frac{(m_A m_B-1)S}{1+q^2}\right)
 \le \eta^2(1+R),\qquad R=\frac{4(n^2-1)d^2}{(1+d^2)^2}.
$$

For $q=1$ with both menus consisting of $n$ zero slopes, both inequalities are equalities. The previous estimate omitted the quadratic multiplicity of the top-ups.

Each input already clicks on mass at least $\eta^2$ by summing over the two signs on each arm against any fixed input on the other arm. By the single-input bounds above, both remaining sign budgets are nonnegative, with sum at most $\eta(1-\eta)$. Add two one-sided blocks of that mass each. On its own block each arm fills the two remaining budgets for each setting and erases otherwise. The other arm always erases. The resulting mass is at most $1-(1-\eta)^2+\eta^2 R$. In Theorem 1, $R<4/81<1/4=((1-\eta)/\eta)^2$. In Theorem 2, $R<4\cdot63\cdot(3/100)^2=567/2500<(103/200)^2=((1-\eta)/\eta)^2$. Hence the mass is below one at the two stated efficiencies. Erase jointly on the remaining mass. All singles and double clicks are exact, hence so are the four single-click cells and the joint erasure.

## Sharpness

Use the Clauser–Horne expression $P_{00}^{++}+P_{01}^{++}+P_{10}^{++}-P_{11}^{++}-P_0^{A,+}-P_0^{B,+}$, whose local upper bound zero follows by taking the indicator of plus on each arm. With slopes $0,\sqrt q$ and $0,-\sqrt q$ the value is

$$
 \frac{\eta q^2}{1+q^2}\left[\eta\left(1+\frac{2}{1+q}\right)-2\right].
$$

It is positive for $\eta>2(1+q)/(3+q)$. For every efficiency above $2/3$, take $q$ small enough to meet this strict inequality and any given positive cone bound. This is the established Eberhard direction of the result. Theorem 1 supplies the converse throughout a neighborhood, including all choices of the additional inputs.

## Wider cone at the requested efficiency

For Theorem 2 it remains to take $0<q\le19/200$. Return to (1). Let

$$
 d=3/100,\quad k=13/4,\quad D=dk,\qquad
 b=1/2+(50/3)d^2,\quad \eta=1/(1+b)=200/303 .
$$

Again $W\le(32/3)(q^2+d^2)<1/9\le s^2$. Here inner means $t_i\le k$. We give different L and R blocks. In L, outer rows are active for plus and outer columns always erase. Except in the private blocks specified below, all outer rows output plus. All unselected settings in this group erase. Inner rows and columns use the following responses. Set $r_i=dt_i$. Take planar unit vectors $a_i,b_j$ representing the phase of $z_i$ and the **conjugate** phase of $w_j$ respectively, so their dot product is the cosine of the phase sum. At zero choose any direction. Write $v_j=|w_j|/d$.

| L block mass | Inner row plus probability | Inner column plus probability |
|---|---|---|
| $1/2$ | $h_i(1-\pi r_i)$ | $h_j$ |
| $2\pi D$ | $h_i(r_i/D)\mathbf1_{a_i\cdot u>0}$ | $h_j(1+v_j b_j\cdot u)/2$ |
| $D^2/2$ | $h_i(r_i/D)^2$ | $h_j v_j^2$ |

Use a uniform shared unit circle vector $u$ in the second block, then independent local coins. Since $\pi D<1$, the probabilities are valid. The integral of $u$ over the forward semicircle with normalized full-circle measure is $a_i/\pi$. The three contributions to the inner double plus therefore sum to

$$
 h_i h_j(1/2 + r_i v_j a_i\cdot b_j+r_i^2 v_j^2/2)=G_{ij}/2.
$$

For finite menus this shared angle can also be replaced exactly by finitely many blocks. Cut the circle at every inner row sign change. On each arc the row responses are constant, so replace the column responses by their arc averages and toss independent local coins. This preserves every two-party table. The [finite-arc test](circle.py) implements this step numerically.

A row spends $h_i(1/2+\pi r_i/2+r_i^2/2)$. A column spends $h_j(1/2+\pi D+D^2 v_j^2/2)$. Write $\ell=(1-D)^2/(1+d^2)$ and $U=(1+D)^2$. The last parenthesis is below $\ell$, using $\pi<22/7$. Top each inner column up to $h_j\ell$ on one block of length $\ell-(1/2+\pi D)$ by randomizing plus versus erasure. All inner rows erase. At this point the outer rows have given plus throughout.

For each inner column $j$ let $H_j$ be the maximum of $h_j\ell$ and its $G_{ij}$ over outer rows. Use a private block of mass $H_j-h_j\ell$ with only this column giving plus, all inner rows erased, and outer row $i$ giving plus with probability $(G_{ij}-h_j\ell)/(H_j-h_j\ell)$. These are valid because $h_j\ell\le G_{ij}\le h_j(1+r_j)^2$ when $j$ is inner. Add the transpose R.

The two groups now realize the required double pluses involving an inner setting. Its total plus charge divided by $h_i$ is at most $3/2+(\pi/2+2)r_i+3r_i^2/2$. Against any input the charge other than a double plus is all erasure. To check the erasure budget subtract the lower bound

$$
 G_{ij}/h_i\ge (1-r_i)^2/(1+d^2)\ge 1-2r_i+r_i^2-d^2 .
$$

The result is at most $b(1+t_i^2)$ because
$(11/7+4)^2<2(50/3-1)$, by completing the square in $t_i$. Thus the inner budgets hold.

The outer plus charge in L is at most

$$
 \ell+\pi D+D^2/2+8(U-\ell).
$$

For each remaining outer pair allocate an individual block of weight $G_{ij}$, giving those inputs plus and **all others minus**. The outer erasure cost is bounded by the preceding L charge. The combined plus and minus cost against an opposite input is at most $9(1+dt_i)^2$, since there are at most eight pair blocks per input and at most one term $G_{ij}$ against the specified inner input. Both bounds fit because for $t\ge k$

$$
 \ell+\pi D+D^2/2+8(U-\ell)\le
 \frac{1+k^2}{2(1+d^2)},\qquad
 9(1+dt)^2\le\frac{1+t^2}{1+d^2}.
$$

Use $\pi<22/7$ in the first inequality. In the second the slack after clearing the denominator is an upward quadratic positive and increasing at $k$. The completion following (1) finishes Theorem 2. The exact checks in [check.py](check.py) cover the numerical margins. No unrestricted violation or exclusion is claimed.
