# An eight-party Bell score minimal under fixing a party

Denis Titov · [PC-91721](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91721) · [problem proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/17984)

**Answer.** Yes. The two extremes attained by the score below are $(1\pm\sqrt{65}/8)/2$. All deterministic assignments give either zero or one, and all quantum scores after fixing any one party belong to $[0,1]$.

[Yang and Qian, *Generation of Bell facets and exact quantum bounds*, arXiv:2612.25647v1](https://arxiv.org/abs/2612.25647v1), Theorem 11.2, constrain the number of parties and the endpoints. Their Example 11.3 supplies the four-party starting pattern. Section 12 asks about existence at eight parties. The new step here is a cyclic family of 21 short words. Its commuting cross terms cancel in seven groups of three pairs by a local sum-of-squares identity. We give a direct verification.

## The score

Index the first seven parties by $i\in\mathbb Z/7$ (actual party $i+1$), with settings $X_i,Y_i$. Write
$$
 A_i=(X_i+Y_i)/2,\qquad B_i=(X_i-Y_i)/2 .
$$
Give the eighth party settings $U,V$. A word with seven slots denotes the product with the indicated local letters, in order $0,\ldots,6$, with a dash for the identity. Let $P_i,Q_i,R_i$ be the right cyclic shifts by $i$ of

```
P_0 = BAAA---
Q_0 = AB-B-B-
R_0 = BBA-BAA
```

Define the two remaining terms $H_A=U\prod_i A_i$, $H_B=V\prod_i B_i$ and set
$$
 T=H_A+H_B+\sum_{i=0}^6(P_i+Q_i+R_i),\qquad F=(I-T)/2 .
$$
This is a real multilinear score after substitution. Each monomial uses at most one setting per party.

## The square

Use only $X_i^2=Y_i^2=U^2=V^2=I$ and commutation between distinct parties. Then
$$
 A_i^2+B_i^2=I,\qquad A_i B_i=-B_i A_i=-[X_i,Y_i]/4 .
$$
A conflict between words is a site with $A$ against $B$. For short words an odd number of conflicts makes the anticommutator zero. Here is the full count table. Row $PQ$, column $j$ compares $P_0$ with $Q_j$, and likewise in the other rows. Each entry counts the slots of the forms $(A,B)$ or $(B,A)$.

```
       j   0 1 2 3 4 5 6
       PP  0 1 1 1 1 1 1
       QQ  0 1 1 1 1 1 1
       RR  0 3 5 1 1 5 3
       PQ  3 1 1 1 1 2 1
       PR  1 3 3 1 1 2 1
       QR  2 1 1 3 1 1 3
```

Every two distinct short words conflict. Each contains an odd number of each letter, so it also conflicts oddly with each long word on the first seven sites.

**Diagonal terms.** A short word specifies a subcube of $\{A,B\}^7$ by fixing its displayed letters. Add the two singleton cubes for the constant words. All are disjoint by the conflicts. Their total size is $14\cdot 2^3+7\cdot 2+2=128$, so they partition the cube. In each squared word insert $A_i^2+B_i^2=I$ at its dashes. The sum of all 23 squares is therefore $\prod_i(A_i^2+B_i^2)=I$.

**Short cross terms.** By the table the only commuting pairs of distinct short words are the seven translates of each of
$$
 (P_0,Q_5),\qquad (P_1,R_6),\qquad (Q_3,R_3).
$$
Put $C_i=A_iB_i$ and $J=B_0 C_1 A_2 C_3 A_5 B_6$. Direct multiplication gives
$$
 P_0Q_5=J,\qquad P_1R_6=-JA_4^2,\qquad Q_3R_3=-JB_4^2.
$$
Indeed the first pair has $AB$ at both conflicts. The latter two have $BA$ at slot 1 and $AB$ at slot 3. Their repeated equal letters are at slot 4. The three products sum to zero, as do their reversed products and every translate. All other short pairs and all short-long pairs anticommute.

**Long cross term.** Seven sign reversals give
$$
 H_AH_B+H_BH_A=[U,V]\prod_i A_iB_i .
$$
Consequently
$$
 \boxed{\displaystyle T^2= I-4^{-7}[U,V]\prod_{i=0}^{6}[X_i,Y_i].}
 \tag{1}
$$

## Deterministic range, freezing and violation

For deterministic signs, all commutators vanish, giving $F\in\{0,1\}$. Set $X_i=Y_i=1$ for all seven and choose $U=\pm1$ to get both values. Fixing any party to two arbitrary signs also kills the product in (1). For every choice of the remaining Hermitian involutions, $T$ is then a Hermitian involution and $F$ an orthogonal projection. This gives the required interval for all states in all finite dimensions.

For the unfrozen experiment take $\sigma_x,\sigma_y$ in this order at every party, including $U,V$. Then
$$
 T^2=I-\frac1{64}\sigma_z^{\otimes 8}.
$$
On the negative-parity space, invariant since $T$ commutes with $T^2$, the squared eigenvalue is $65/64$. For a concrete witness let $e=|00000001\rangle$ in the stated party order. It has negative parity and $\langle e,Te\rangle=0$, since each term flips a nonempty subset of the bits. The normalized states
$$
 \psi_\pm=\frac{1}{\sqrt2}\left(e\pm\frac{8}{\sqrt{65}}Te\right)
$$
satisfy $T\psi_\pm=\pm(\sqrt{65}/8)\psi_\pm$ by direct substitution. They attain one score below zero and one above one. Finally $\|[X_i,Y_i]\|\le2$ and $\|[U,V]\|\le2$ imply $\|T\|^2\le 1+2^8/4^7=65/64$ in general, proving optimality of the two endpoints for this score.
