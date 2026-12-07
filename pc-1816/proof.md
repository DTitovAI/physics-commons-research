# Three arbitrary qutrit settings have a uniformly positive local component

Consider a bipartite behavior from an arbitrary shared density operator and arbitrary finite POVMs. Suppose Alice has three inputs. Write $\rho$ for Bob's reduced state, and $[s]_+=\max(s,0)$. The behavior has a convex decomposition into a local behavior of weight at least
$$
 L(\rho)=\frac{[3\operatorname{tr}\rho^2+2\operatorname{tr}\rho^3-1]_+^2}{128}
 \tag{1}
$$
and a nonsignaling remainder. There is no restriction on either party's number of outputs or Bob's number of inputs. If Bob has dimension at most three, then $L(\rho)\ge1/2592$. The same constant applies to mixtures of pure states of Schmidt rank at most three, even if their local supports differ. At most three inputs are covered by duplicating settings. Interchanging the parties gives the identical restriction when it is Bob who has at most three inputs.

In particular **both parties need at least four inputs** for a finite qutrit–qutrit game with a perfect quantum strategy and no perfect classical one. Together with the explicit four-by-twelve game in these materials, this gives the exact minimum of the *smaller* input alphabet. The global minimum of the **product** is only bounded below by 16. Cabello's five-by-nine construction still gives an upper bound of 45. [Four-input construction and its optimality for fixed bases](four-bases.md) · [Cabello's upper bound](https://arxiv.org/abs/2508.07335)

## 1. A quantitative obstruction to excluding three pure states

Let $v_i$, $1\le i\le3$, be unit vectors in any complex Hilbert space and let $r_{ij}=|\langle v_i,v_j\rangle|$. Put
$$
 d=r_{12}^2+r_{23}^2+r_{31}^2+2r_{12}r_{23}r_{31}-1.
$$
For every POVM $(B_b)_b$, its unavoidable common probability obeys
$$
 \epsilon=\sum_b\min_i\langle v_i,B_b v_i\rangle\ \ge\ [d]_+^2/128.
 \tag{2}
$$
The overlap criterion for exact exclusion of three pure states is classical. We give an explicit error estimate needed for a uniform local weight. [Caves, Fuchs and Schack](https://arxiv.org/abs/quant-ph/0206110) · [Molina](https://arxiv.org/abs/1702.06449)

Assign each outcome $b$ to an index that minimizes its probability and sum the assigned effects to $E_i$. Let $\epsilon_i=\langle v_i,E_i v_i\rangle$, so $\sum_i\epsilon_i=\epsilon$. Dilate the POVM by the isometry $v\mapsto u=\bigoplus_j\sqrt{E_j}v$. From $u_i$ delete its $i$th block to obtain $u'_i$. The deletion has norm $\sqrt{\epsilon_i}$.

The comparison matrix $C$ has diagonal 1 and entries $-r_{ij}$ off the diagonal. Form $C'$ with the same diagonal and off-diagonals $-|\langle u'_i,u'_j\rangle|$. Then $C'\succeq0$. Indeed, each block contains at most two surviving vectors. The associated two-by-two Gram matrix remains positive after replacing its off-diagonal entries by minus their absolute value. Each pair survives together in exactly one block, so the sum of these positive matrices has off-diagonal entries precisely those of $C'$. Add the deleted diagonal norms to restore ones.

The off-diagonal change has magnitude at most $\sqrt{\epsilon_i}+\sqrt{\epsilon_j}$ by the triangle inequality and contractivity of deletion. Consequently $\|C-C'\|_{\rm op}\le\|C-C'\|_F\le\sqrt{8\epsilon}$. On the other hand $\det C=-d$. For $d>0$, interlacing with the positive two-by-two principal submatrices gives one negative eigenvalue $\lambda$ and two positive ones. Gershgorin gives $\lambda\ge-1$. The two positive eigenvalues sum to $3-\lambda\le4$ and so have product at most 4. Therefore $-\lambda\ge d/4$. Positivity of $C'$ now gives $d/4\le\sqrt{8\epsilon}$, proving (2). The case $d\le0$ is immediate.

## 2. Three ensembles from a common density

For each Alice input refine the positively weighted conditional states at Bob into rank-one terms $p_i(t)P_i(t)$, where $t$ includes Alice's coarse output and a refinement label, and $P_i=|v_i\rangle\langle v_i|$. Zero-weight labels are omitted. Each ensemble separately averages to $\rho$ by no signaling. Draw one label independently from each ensemble. Then
$$
 \mathbb E\,r_{ij}^2=\operatorname{tr}\rho^2,\qquad
 \mathbb E\,r_{12}r_{23}r_{31}
 =\mathbb E|\operatorname{tr}(P_1P_2P_3)|
 \ge |\operatorname{tr}\rho^3|.
$$
The equality for the *mean before taking the absolute value* follows by independence and multilinearity of the ordered product. Jensen's inequality gives $\mathbb E(([d]_+)^2)/128\ge L(\rho)$.

## 3. A single local component for all of Bob's settings

For a sampled triple $\boldsymbol t$, put $w=[d]_+^2/128$. For each Bob input $y$, let $m_y(b)=\min_i\langle v_i,B_{b|y}v_i\rangle$ and $\epsilon_y=\sum_b m_y(b)$. Alice's deterministic response is the corresponding sampled label. Bob's response at input $y$ is the probability distribution $m_y(b)/\epsilon_y$. If $w=0$ the response can be chosen arbitrarily. Otherwise (2) ensures $\epsilon_y\ge w>0$ simultaneously for all $y$. The subnormalized local component is the mixture of these local responses with weights $w\prod_i p_i(t_i)$.

For each $i,t_i,y,b$, the contribution to this event is bounded by $p_i(t_i)\langle v_i,B_{b|y}v_i\rangle$: apply $w\,m_y(b)/\epsilon_y\le m_y(b)$ and average over the other two independently sampled labels. Summing over refinements preserves the inequality for the original outcomes. Subtracting this subbehavior leaves nonnegative entries and preserves the nonsignaling identities. The local part has total weight $\mathbb E w$. For a qutrit, $\operatorname{tr}\rho^2\ge1/3$ and $\operatorname{tr}\rho^3\ge1/9$, giving the stated constant. For a pure state use Bob's Schmidt support. Combining decompositions termwise extends the qutrit constant to Schmidt number three.

Another consequence of (1) is that a three-input perfect quantum game without a perfect classical strategy would require $\operatorname{tr}\rho^2\le(\sqrt{17}-3)/4$ in general dimension. This uses $\operatorname{tr}\rho^3\ge(\operatorname{tr}\rho^2)^2$, by Cauchy–Schwarz on the eigenvalues. For a game of classical value $\omega_c$, the quantum win probability in the stated qutrit class is at most $1-(1-\omega_c)/2592$. Only question pairs with positive referee probability enter this conclusion.

## Relation to the submitted problem

[Renner et al., arXiv:2604.26605v1](https://arxiv.org/pdf/2604.26605v1), Theorem 2 and Appendix B, characterize full nonlocality through exclusion of the conditional states for every deterministic assignment on Alice’s side. Their Theorem 3 and Section V already show that four mutually unbiased bases (MUBs) suffice for a maximally entangled qutrit pair. We credit that framework and the four-input sufficiency result to them.

[Zambrini Cruzeiro and Cabello, Appendix C.3](https://arxiv.org/pdf/2611.36617#page=10) allow one of Alice’s three settings to have any finite number of outcomes when each of the other two has at most three. Their argument also covers the commuting-operator setting. Here every setting on both sides can have any finite number of outcomes, with local Hilbert spaces of dimension at most three. The quantitative claim is a local weight of at least $1/2592$ for every such qutrit correlation with at most three inputs on one side.

We submit three refinements for review. They are the explicit $4\times12$ Hesse realization, the proof that twelve Bob settings are optimal for this maximally entangled qutrit state and these four Alice bases, and the uniform $1/2592$ lower bound on the local fraction with at most three inputs on one side and arbitrary finite qutrit POVMs. The twelve-setting minimum is conditional on the stated state and bases. The [two-input obstruction](https://arxiv.org/abs/quant-ph/0610175) is dimension independent. The [constructive checker](checker-result.json) tests only the exhibited game. The analytical local-weight argument and fixed-basis minimum require separate review. [Problem statement](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1816)
