# Exact change in an isolated record test after an earlier binary event

This resolves an input-data question from [#4242, §4](https://github.com/DTitovAI/physics-commons-research/blob/c351b17759733c37b20973effd6cdcaf4894c0ac/pc-14213-three-bits/proof.md). The earlier safe interval was $|q-x|\le\sqrt{p(1-p)}$. The interval below is exact for the three **mean errors**. Optimizing a further coarse-event discrepancy with the same three errors would be an additional problem.

## Theorem 3

For binary events $P,Q$ and specified binary readouts $R,S$ let $[R,Q]=[R,S]=0$ componentwise. In the same final frame as the [main proof](proof.md), put
$$
 p=\sum_i\|(I-R_i)P_i\psi\|^2,\quad x=\sum_j\|(I-S_j)Q_j\psi\|^2,\quad
 q=\sum_{i,j}\|(I-S_j)Q_jP_i\psi\|^2.
$$
Here $x$ tests the second record by itself, while $q$ tests it after the first event with its outcome ignored. A triple of probabilities $(p,x,q)$ is achievable if and only if
$$
 r=2q-x\ \in[0,1],\qquad
 |1-2p|\le\sqrt{x r}+\sqrt{(1-x)(1-r)}.                              \tag{1}
$$
In particular when $x=0$, **every** value in
$$
 0\le q\le 2p(1-p)
$$
is possible and no larger one is. At $p=1/10$ this gives $9/50$ in place of the earlier upper bound $3/10$.

### Necessity

Write $X=P_0-P_1$, $Z=R_0-R_1$ and $M=\sum_j Q_j(I-S_j)Q_j$. This is a positive contraction commuting with $Z$. By the binary projection identity in §2 of the main proof, $\|(X-Z)\psi\|^2=4p$, so $\operatorname{Re}\langle Z\psi,X\psi\rangle=1-2p$. The two vectors $Z\psi$ and $X\psi$ have respective $M$ expectations $x$ and $r$. For the second one expand
$$
 \sum_i P_i M P_i=(M+X M X)/2 .
$$
Split their inner product with $M+(I-M)$ and apply Cauchy to each term to obtain (1). Purification includes mixed inputs.

### Sufficiency and endpoints

Use two orthogonal real planes with orthonormal bases $(u_0,v_0),(u_1,v_1)$. Let $Q_j$ project onto plane $j$. Set both indicated readouts initially to constant zero on distinct auxiliary factors. Then $Z=I$ on the active space and $M=Q_1$ there. Denote the right side of (1) by $A$ and put $c=(1-2p)/A$ when $A>0$. When $A=0$ we must have $p=1/2$ and may set $c=0$. Take
$$
 \psi=\sqrt{1-x}\,u_0+\sqrt x\,u_1,\qquad
 v=\sqrt{1-r}\,(c u_0+\sqrt{1-c^2}\,v_0)+
       \sqrt r\,(c u_1+\sqrt{1-c^2}\,v_1).
$$
Then both vectors are unit, $\langle\psi,v\rangle=1-2p$, and their masses on plane one are $x,r$. Use the real reflection $X=I-2|b\rangle\langle b|$ with $b=(\psi-v)/\|\psi-v\|$ for $\psi\ne v$, and $X=I$ otherwise. It sends $\psi$ to $v$. Taking $P_0=(I+X)/2$ and $P_1=(I-X)/2$ realizes the specified triple by the identities above. Null projectors on the active support can be extended on unused subspaces.

If balanced observed labels are desired, attach two independent fair classical bits on orthogonal flag sectors. In each sector relabel each event and its own readout by the same exclusive-or with its flag bit. Prepare copies of the two flags in disjoint fragment banks and keep separate copies as controls. All errors and commutations are unchanged. For either event and either indicated ensemble its observed label is then uniform and independent of the error indicator. The recorded bit alone is an optimal guess whenever the corresponding error is at most one half. This last statement assumes access only to the indicated fragment.
