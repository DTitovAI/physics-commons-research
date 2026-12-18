# A sixteen-party section of the quantum entropy cone is nonpolyhedral

Denis Titov · Independent researcher · PC-2304

## Result and scope

For every $N\ge16$, the closure $K_N$ of the von Neumann entropy vectors of finite-dimensional states on $N$ parties is **not polyhedral**. This leaves $4\le N\le15$ undecided here. Logarithms are to base two. Set the empty entropy to zero and use $f(X|Y)=f(XY)-f(Y)$ throughout.

This is a proposed improvement of the twenty-party threshold in [Xuyang Peng, *Nonpolyhedrality of the quantum entropy cone*, v1](https://hexagonmath.org/pdf/2612.02058v1), Theorem 1. We use his averaging inequality (Lemma 6), the path probability estimate (Proposition 11), and the conditional entropy estimates (Lemmas 9–10). Our changes concern the **section** needed for a contradiction. We can afford an error proportional to a conditional mutual information that vanishes on the relevant face. This saves two data registers. We also use two auxiliary parties, each carrying a *joint* label. We remove them before estimating the output entropy. The placement of the first spectral projection is important for this second saving.

## 1. A linear section and a criterion

For a real set function on four labels write
$$
\begin{aligned}
P&=I_f(a:b|c), & Q&=I_f(a:c|b), &R&=I_f(b:c|a),\\
\mathcal D&=I_f(a:b)-I_f(a:b|d)-I_f(c:d),\\
M_t&=-t\mathcal D+\tfrac12t(t+3)P+\tfrac12t(t+1)Q+R .
\end{aligned}
$$
Here $I_f(x:y|z)=f(xz)+f(yz)-f(z)-f(xyz)$. There are fourteen data parties in four disjoint groups

| Group | Parties |
|---|---|
| 1 | $a_1,b_1,c_1,d_1$ |
| 2 | $a_2,d_2$ |
| 3 | $a_3,b_3,c_3,d_3$ |
| 4 | $a_4,b_4,c_4,d_4$ |

Add two more parties $U_-,U_+$, each with label set $\{b,c\}$. Each data party has its single lowercase label. For a set $J$ of the sixteen parties let $(Ef)(J)$ be $f$ of the union of their label sets. This is an injective linear map by group 1. Write $K=\{f: Ef\in K_{16}\}$. Every classical four-variable entropy vector belongs to $K$, since one can repeat classical variables and store the ordered pair $(b,c)$ at each auxiliary party. We impose no such realization on quantum points of the section.

**Section inequality.** For $f\in K$ and every integer $s\ge2$,
$$
M_{s-1}(f)+(s-1)(s-2)Q(f)\ge0. \tag{1}
$$

Here is why (1) suffices. On $K$, strong subadditivity on group 1 gives $P,Q\ge0$. If $P+Q=0$, then $(s-1)\mathcal D\le R$ for every $s$, so $\mathcal D\le0$. Were $K_{16}$ polyhedral, so would be its linear preimage $K$. On a finite generating set, take the maximum of zero and all ratios $\mathcal D/(P+Q)$ with positive denominator. Zero denominators contribute nonpositive numerators. Thus a finite $L$ would satisfy $\mathcal D\le L(P+Q)$ throughout $K$.

Use the classical curve in Peng §2, with probabilities $\epsilon,p,p,p$ on $abcd=0000,0011,0101,1010$, where $p=(1-\epsilon)/3$. Conditioning separately on $c$ or on $d$ fixes one of $a,b$ in each cell. Hence $P=I(a:b|d)=0$. At $\epsilon=0$ we have $c=1-b,\ d=1-a$, and $Q=\mathcal D=0$. Adding the atom of mass $\epsilon$ changes a marginal entropy by $\epsilon\log(1/\epsilon)+O(\epsilon)$ when a new symbol appears, and by $O(\epsilon)$ otherwise, by expanding the old positive masses. In $Q=f(ab)+f(bc)-f(b)-f(abc)$ the new symbols in $bc$ and $abc$ cancel to leading order. Among $a,b,c,d,ab,cd$, only $cd$ gains a symbol. Therefore
$$
P+Q=O(\epsilon),\qquad \mathcal D=\epsilon\log(1/\epsilon)+O(\epsilon).
$$
This contradicts the finite $L$. For $N>16$ the projection of $K_N$ to the first sixteen parties equals $K_{16}$ by marginalization and extension with pure parties, also for convergent sequences. Linear projections of polyhedral cones are polyhedral. It remains to prove (1).

## 2. Moving one term of the averaging bound

Fix $s$. Put $m=2s-1,\ u=1/s,\ v=1-u,\ \alpha=(s+1)/2,\ \beta=(s-1)/2,\ w=(s-1)(s-2)/s$. In a **single** quantum state on $B,C$ and $s$ pairs $A_i,D_i$, let $g_i$ be the entropy function of $A_i,B,C,D_i$ and $G$ the full entropy. Then
$$
\begin{aligned}
\Phi(f)&=m[f(abcd)-v f(bc)]+M_{s-1}(f)/s,\\
\sum_i\Phi(g_i)&\ge mG . \tag{2}
\end{aligned}
$$
Indeed $\Delta=S(BC)+\sum_i S(A_iD_i|BC)-G$ is nonnegative by strong subadditivity. Peng Lemma 6 gives $\sum_i M_{s-1}(g_i)/s\ge-m\Delta$, and the remaining sum in (2) equals $m(G+\Delta)$. This result allows arbitrary correlations across the pairs.

For clarity, the averaging step can also be seen by ordering $X_i=A_iD_i$, writing $Y_i=A_1\cdots A_{i-1}$ and $\delta_i=I(X_i:X_{<i}|BC)$. Then $\sum_i\delta_i=\Delta$. By the chain rule $I(A_j:B|CY_j)\le P_j+\delta_j$, where $P_j=P(g_j)$, and the version with $B,C$ exchanged has $Q_j$. For $i>1$, adjoining $D_i$ and then $C$ or $B$ yields
$$
I(A_i:Y_i)\le J_i+I(Y_i:D_i|C)+I(A_i:Y_i|BD_i),
\quad J_i=I(A_i:B|D_i)+I(C:D_i).
$$
The two remainders are bounded by $I(Y_i:B|C)+\delta_i$ and $I(Y_i:C|B)+\delta_i$ respectively, by adjoining $B$ to $D_i$ in the first, and bounding the second by $I(Y_i:X_i|B)$ and adjoining $C$. Thus their sum is at most $\sum_{j<i}(P_j+Q_j)+2\Delta$. Also $\sum_i I(A_i:B|Y_i)=I(A_1\cdots A_s:B)\le I(B:C)+\sum_i P_i+\Delta$. Add the bounds using $I(A_i:B)\le I(A_i:B|Y_i)+I(A_i:Y_i)$. On averaging, the coefficient of $J_i$ is $v$, and each index has $\beta$ successors on average. Substitution of $R_i=I(B:C)-I(A_i:B)+P_i$ gives the stated Lemma 6 estimate.

Peng's Table 1 uses $w f(ad|bc)$. Replace this by
$$
 w[f(d|abc)+f(a|b)]=w[f(ad|bc)+Q(f)].
$$
Thus $\Psi=\Phi+wQ$ still satisfies $\sum_i\Psi(g_i)\ge mG$. The complete new table for $\Psi$ follows by expansion. A row means its weight times $f(X|Y)$.

| Group $r$ | $X$ | $Y$ | Weight |
|---|---|---|---|
| 1 | $a$ | $b$ | $\alpha-u+w$ |
| 1 | $b$ | $a$ | $u$ |
| 1 | $ab$ | $cd$ | $v$ |
| 2 | $d$ | $a$ | $v$ |
| 3 | $a$ | $c$ | $\beta$ |
| 3 | $ac$ | $\varnothing$ | $1$ |
| 3 | $d$ | $abc$ | $s+w$ |
| 4 | $bd$ | $\varnothing$ | $v$ |
| 4 | $c$ | $abd$ | $v$ |

Every coefficient is nonnegative. In particular group 2 now needs only $a_2,d_2$. No positivity of a *conditional entropy* is used.

## 3. The common experiment

Fix **any** input state $\rho$ on the sixteen parties, with entropy function $h$. It need not be on the section. A rate bound $a_n\preceq r$ means $a_n\le 2^{nr+o(n)}$ and $\succeq$ denotes the corresponding lower bound. We take $n\to\infty$ with $s,\rho$ fixed.

Let $T$ consist of the fourteen data registers and $D_x$ of all data registers with label $x$. For $x=b,c$ split these as $D_x^-=x_1$ and $D_x^+=x_3x_4$. The two ports are
$$
V_\pm=U_\pm D_b^\pm D_c^\pm,\quad
\mu=I_h(V_+:V_-),\quad \mu_0=I_h(U_+:U_-),\quad
\gamma=(s-1)(\mu-\mu_0)\ge0 .
$$
In particular, when $h=Ef$, both mutual informations equal $f(bc)$.

Start with $s$ independent vertices. At each vertex use $\omega=\rho^{\otimes n}$. A symbol $P_J$ denotes the spectral projection of $\omega_J$ onto the nonzero eigenvalues with $|-n^{-1}\log\lambda-h(J)|\le n^{-1/4}$. For registers subsequently placed at different vertices the projection still uses the *correlated* single-input marginal under the indicated relabeling. In all operator products the rightmost factor acts first.

The law of large numbers with the variance bound gives acceptance $1-o(1)$ for each projection on its reference. Any fixed product of these projections on a common reference disturbs its purification by $o(1)$ in norm, by telescoping with remaining contractions on the left. Directly from the spectral window the rank has upper rate $h(J)$ and $\|P_J\omega_J P_J\|_\infty\preceq-h(J)$. We use
$$
\|\operatorname{Tr}_X P_Y P_{XY}P_Y\|_\infty\preceq h(XY)-h(Y) \tag{3}
$$
by bounding $P_{XY}\le 2^{nh(XY)+o(n)}\omega_{XY}$ and tracing. Subsequent separate contractions on $X$ and $Y$ preserve this bound, by positivity of the partial trace and cycling factors on the traced side.

**Data operations.** First apply $P_T$ on each vertex, **excluding both auxiliary registers**. Next use the following disjoint products on the four groups. Inside each line all subscripts other than the group index refer to that group.
$$
\begin{array}{ll}
 W_1=(P_aP_b)P_{ab}P_{cd}P_{abcd}, & W_2=P_aP_{ad},\\
 W_3=P_cP_{ac}P_{abc}P_{abcd}, & W_4=P_{bd}P_{abd}P_{abcd}.
\end{array}
$$
For each row $(r,X,Y)$ there is a left factor $W$ of $W_r$ supported on $X_rY_r$ with
$$
\|\operatorname{Tr}_{X_r}WW^\dagger\|_\infty\preceq h(X_r|Y_r).
\tag{4}
$$
For rows using two letters use the left part through the corresponding pair projector, inclusive. The two unconditional rows use its rank. For the full four-letter rows use the whole product, with $P_{cd},P_{abc},P_{abd}$ respectively next to $P_{abcd}$ in (3). In each case the remaining outer factors act separately on the two sides.

Group equal labels at each vertex by applying the four disjoint filters
$$
K_x=J_x P_{D_x}\prod_{r:x_r\in D_x}P_{x_r},
\qquad J_b=P_{D_b^-}P_{D_b^+},\quad J_c=P_{D_c^-}P_{D_c^+},\quad J_a=J_d=1.
$$
From (3), discarding the outer or inner projections by contractivity as appropriate,
$$
\begin{aligned}
\|\operatorname{Tr}_{D_x\setminus x_r}K_x^\dagger K_x\|_\infty&\preceq h(D_x)-h(x_r),\\
\|\operatorname{Tr}_{D_x^\pm}K_x K_x^\dagger\|_\infty&\preceq h(D_x)-h(D_x^\mp) \quad(x=b,c).
\end{aligned} \tag{5}
$$

**Edge operations.** On each internal edge $j=1,\ldots,s-1$ place the plus port of vertex $j$ next to the minus port of vertex $j+1$. Use
$$
 F_j=P_{U_+U_-}(P_{U_+}\otimes P_{U_-})
$$
on the two auxiliary parties. Separately for $x=b,c$ write $Z_{x,j}=D_x^+(j)D_x^-(j+1)$ and apply
$$
 H_{x,j}=P_{Z_{x,j}}(P_{D_x^+}\otimes P_{D_x^-}).
$$
At the free ends $Z_{x,0}=D_x^-(1)$ and $Z_{x,s}=D_x^+(s)$ use the single corresponding projection. A symbol $h(Z)$ denotes the entropy of the corresponding subset of one input. For a constituent half $L$ of an edge $Z$ the bound
$$
 \|\operatorname{Tr}_{Z\setminus L}H^\dagger H\|_\infty\preceq h(Z)-h(L) \tag{6}
$$
follows from (3), including the trivial end case. All these edge tests are on disjoint registers. In particular the $F_j$ commute with **every** data operation.

Discard all auxiliary registers and normalize. The resulting state $\nu$ has $A_i=D_a(i)$, $D_i=D_d(i)$, $B$ consisting of all $Z_{b,j}$ and $C$ of all $Z_{c,j}$. Each data register occurs once. This is the one state for (2).

## 4. Controlling the success cost after discarding the auxiliary parties

Let $p$ be the trace before normalization and $p_0$ the success probability for only the $F_j$ on the original product of vertices. We claim
$$
p\succeq -(s-1)\mu,\qquad p_0\preceq -(s-1)\mu_0 . \tag{7}
$$
For the lower bound use Peng Proposition 11 with $X=V_+,Y=V_-$. Include the end projections in the vertex operations. Before testing the internal edges, each subnormalized vertex marginal on its ports is $o(1)$ in trace norm from the original, by the fixed-product disturbance estimate. The edge contraction $F_j H_{b,j}H_{c,j}$ has success $1-o(1)$ on the correlated reference $\omega_{V_+V_-}$ by that same estimate. These are exactly the two hypotheses of the path bound. In particular no independence of the two ports at a vertex is assumed.

Here are details of that bound to make the dependence on the relabeling explicit. Say a positive message on $X$ has lower rate $r$ on typical mass if it dominates $2^{nr-o(n)}G_X$ for a projection of $\omega_X$-mass $1-o(1)$. An operator $o(1)$ in trace norm from $\omega_X$ has this property with $r=-h(X)$ by cutting at $2^{-n(h(X)+2n^{-1/4})}$. Indeed the part below the cut has negligible trace on $P_X$ by rank and negligible trace off $P_X$ by closeness. Any projection of typical mass has rank at least $2^{nh(X)-o(n)}$ by compressing the reference to $P_X$.

Across a successful edge contraction $A$, replace the incoming message by its lower bound, using positivity of partial contraction with $A^\dagger A$. For the projection part let $B'=\operatorname{Tr}_X[A^\dagger A(G_X\otimes1)]$, and let $L$ project onto $B'$ below $2^{n(h(XY)-h(Y)-4n^{-1/4})}$. For a purification $\xi$ of the correlated reference,
$$
\|A(G_X\otimes LP_Y)P_{XY}\xi\|^2
\le 2^{-n(h(XY)-n^{-1/4})}\operatorname{Tr}(P_YLB'LP_Y)
\le 2^{-2n^{3/4}}.
$$
This uses the rank of $P_Y$. With $L$ replaced by the identity the norm tends to one, by disturbance and success. Thus the complementary term has norm tending to one. Removing the contractions $A,G_X$ and undoing $P_Y P_{XY}$ on the reference shows $1-L$ has typical mass. The edge therefore adds $h(XY)-h(Y)$ to the lower rate. Passing through the next vertex adds $-h(X)$, since conditioning its subnormalized state on a projection of typical incoming mass leaves its outgoing marginal $o(1)$ from $\omega_X$ in trace norm (the positive difference has vanishing trace). Starting at $-h(X)$, each step costs $\mu$ and the final trace restores $h(X)$ by rank. This proves the first bound in (7).

For $p_0$ trace the last vertex first. The induced effect on the previous $U_+$ is bounded above by
$$
\|P_{U_-}\omega_{U_-}P_{U_-}\|_\infty
 P_{U_+}(\operatorname{Tr}_{U_-}P_{U_+U_-})P_{U_+}.
$$
Its norm has upper rate $-\mu_0$ by (3). Replace it by that norm times the identity and repeat. This proves the other part of (7). Consequently $\log(p_0/p)\le n\gamma+o(n)$.

**Entropy of all data.** Move the auxiliary tests to the beginning and trace out the auxiliary parties at once. The resulting subnormalized data operator is bounded in positive order by $\omega_T^{\otimes s}$, since the joint auxiliary effect is at most the identity. To see this, pair the difference with any positive test on the data. After $P_T^{\otimes s}$ its norm has upper rate $-s h(T)$, preserved by all remaining contractions. Thus
$$
\liminf_{n\to\infty}G/n\ge s h(T)-(s-1)\mu \tag{8}
$$
by $G\ge-\log\|\nu\|_\infty$ and (7). Projecting the full sixteen-party input first would not justify this argument.

## 5. Upper rates from the same product

We spell out the argument because replacing one ordering of filters by a different ordering for another row would invalidate the conclusion.

If the net data filter has a left factor $M$ acting on $XY$, let $u'$ be the subnormalized marginal there immediately before $M$. It has trace at most $p_0$ by the order just justified. The output marginal is $Mu'M^\dagger/p$. Peng Lemma 9 gives
$$
 S_\nu(X|Y)\le\log\|\operatorname{Tr}_X MM^\dagger\|_\infty+\log(p_0/p). \tag{9}
$$
Indeed put $L=MM^\dagger$ and use the tangent upper bound for the concave conditional entropy at $L/\operatorname{Tr}L$ on its support. The term on $Y$ is at most $\log\|\operatorname{Tr}_X L\|_\infty$. The remaining term $-\operatorname{Tr}\nu_{XY}\log L$ is bounded by $\log\operatorname{Tr}\nu_{XY}L^+$ by Jensen, and $M^\dagger L^+M\le1$ for the support inverse.

Starting with $W$ on $X_1Y_1$ and extending to $X=X_1X_2,Y=Y_1Y_2$ by contractions $M=(K_X\otimes K_Y)W$, we also use
$$
\|\operatorname{Tr}_X MM^\dagger\|_\infty
\le\|\operatorname{Tr}_{X_2}K_X^\dagger K_X\|_\infty
   \|\operatorname{Tr}_{X_1}WW^\dagger\|_\infty. \tag{10}
$$
This is Peng Lemma 10. Cycle the $X$ factors inside the partial trace, bound the resulting positive insertion on $X_1$ by its norm, and use contractivity on $Y$. Thus enlargement on the conditioning side has no extra cost.

At vertex $i$ for a row $(r,X,Y)$, start with (4). Extend each letter in $XY$ by its $K_x$ there. For each shared letter $b,c$ involved, also use both incident $H$ factors, including free ends where applicable. This gives a left factor of the *unchanged* data filter. In time order take the suffix of the group operations specified by (4), then the indicated label operations, then the indicated edge operations. Other group operations precede this suffix or are disjoint from it. Unselected label operations commute back across the selected group suffix because they use other letters or other vertices. Unselected edge operations use no wire of the chosen label operations. Operations on the opposite halves of incident edges that precede the selected edge tests can stay before the suffix. This justification uses only interchanges on disjoint wires.

Write $\widehat X,\widehat Y$ for the resulting sets using the local groups for $a,d$ and both incident edges for $b,c$. For $x=b,c$ denote by $L_{x,j,i}$ the half at $i$ of edge $j=i-1,i$. Applying (9) and (10) twice with (4)–(6) yields
$$
\begin{aligned}
\limsup_n S_\nu(\widehat X|\widehat Y)/n
&\le h(X_r|Y_r)+\gamma+\sum_{x\in X}[h(D_x)-h(x_r)]\\
&\quad+\sum_{x\in X\cap\{b,c\}}\ \sum_{j=i-1}^{i}
       [h(Z_{x,j})-h(L_{x,j,i})].
\end{aligned} \tag{11}
$$
All terms added to $h(X_r|Y_r)$ vanish at $h=Ef$.

To get the whole $g_i(X|Y)$ first include all missing conditioning edges, using strong subadditivity. Append missing edges of letters in $X$ by the chain rule, proceeding away from $i$ on each side. Each new edge can be bounded by conditioning only on the preceding edge of the same letter, again by strong subadditivity. For a step from $j-1$ to $j$, $1\le j\le s$, use $K_x$ at vertex $j$ as the starting left factor, with its plus half on the entropy side. Extend by the two incident $H$ factors. Equations (5), (6), (9), (10) give
$$
 \limsup_n S_\nu(Z_{x,j}|Z_{x,j-1})/n
 \le h(D_x)-h(D_x^-)+h(Z_{x,j})-h(D_x^+)+\gamma . \tag{12}
$$
For the reverse step swap the two signs and replace $Z_{x,j}$ on the right by $Z_{x,j-1}$. These factorizations again involve precisely the incident edges after $K_x$. Both right sides vanish at $Ef$. The resulting rate for each row is an explicit continuous linear function $c_{i,r,X,Y}(h)$, obtained by adding (11) and the required instances of (12). At $Ef$ it equals $f(X|Y)$.

## 6. Passing to the section

Apply (2) with $\Psi$ to the common state. Divide by $n$, use (8) and the row bounds with nonnegative weights $\lambda$, and take limits at fixed input. For its entropy vector we obtain
$$
m[s h(T)-(s-1)\mu]\le \sum_i\sum_{r,X,Y}\lambda_{r,X,Y}\,c_{i,r,X,Y}(h).
$$
This linear inequality passes to $K_{16}$ by continuity. Substitute $h=Ef$ to get
$$
 m[s f(abcd)-(s-1)f(bc)]\le s\Psi(f).
$$
By Section 2 this is (1). No uniform typicality assertion across growing input dimensions or across path lengths is required. The argument takes the tensor-power limit first, then uses closure for each fixed $s$, and only then uses arbitrarily large $s$ on the face.

The proof gives a nonpolyhedral linear section. It makes no claim of irredundancy of this modified family or of equivalence with Peng's balanced image.
