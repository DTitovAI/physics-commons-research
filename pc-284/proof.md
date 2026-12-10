# How much three-setting Bell violation can a public-input zero-key certificate support?

Denis Titov · Independent researcher

**Theorem.** In the binary-output, three-input-per-party nonsignaling scenario, the maximum Collins–Gisin $I_{3322}$ over behaviors admitting a separate product-at-the-announced-pair nonsignaling decomposition for each of the nine input pairs is $1/3$. Two components per pair suffice to attain it, with all CHSH expressions at most 2. The upper bound allows real probabilities and arbitrarily many components. The exhibited distribution is postquantum.

## The feasible class and its operational meaning

Write $a_x=P(A=0|x)$, $b_y=P(B=0|y)$, $q_{xy}=P(00|xy)$. A subnormalized behavior has mass $w$ and coordinates $(w,a_0,a_1,a_2,b_0,b_1,b_2,q_{00},\ldots,q_{22})$. Its row at $xy$ is $(q,a_x-q,b_y-q,w-a_x-b_y+q)$. Thus using the same marginal coordinates for every row enforces nonsignaling, and entrywise nonnegativity completes the conditions. Use the Collins–Gisin convention
$$
 I=\sum_{xy}M_{xy}q_{xy}-2a_0-a_1-b_0,\qquad
 M=\begin{pmatrix}1&1&1\\1&1&-1\\1&-1&0\end{pmatrix}.
$$
Local behaviors have $I\le0$.

For each public pair $z=(x,y)$, the certificate gives subnormalized nonsignaling boxes $P^z_e$ summing to the same $P$. The normalized outcomes at $xy$ must be independent given $e$. In a nonzero component this reads $wq_{xy}=a_x b_y$. The decompositions for different $z$ may differ. They define one nonsignaling tripartite extension with Eve's input $z$ and output $e$ because the Alice–Bob marginal is independent of $z$ and each subbox is nonsignaling. After learning the settings Eve chooses the matching input. Conditional mutual information vanishes, including for a public mixture of setting pairs. Applied independently to each direct measurement, this gives zero key rate under subsequent local processing and public discussion. This is the public-setting specialization of the squashed-nonlocality upper bound. [Winczewski, Das and Horodecki, Theorem 1 and Definition 3](https://arxiv.org/html/1903.12154v7)

## An attaining behavior

Take $a=(1,1,1)/3$, $b=(2,2,1)/3$ and
$$
 q=\tfrac13\begin{pmatrix}1&1&1\\1&1&0\\1&0&0\end{pmatrix}.
$$
Then $I=1/3$. The following four deterministic local response functions suffice. Each bit string gives the actual output at successive inputs 0, 1, 2.

| Label | Alice | Bob | Public pairs |
|---|---|---|---|
| D1 | 011 | 000 | 00, 02, 22 |
| D2 | 110 | 011 | 01, 21 |
| D3 | 111 | 101 | 10, 20 |
| D4 | 101 | 001 | 11, 12 |

At a listed pair use the two subboxes $D_j/3$ and $P-D_j/3$. They have masses $1/3$ and $2/3$. Subtracting the indicated deterministic atom leaves all rows nonnegative. At the matching pair the residual has only a single possible value for at least one party. Both components therefore have product rows there. The complete tables in [the witness](submission/witness.json) permit a direct check of every entry and of all 72 CHSH expressions. Their maximum is exactly 2.

## A rational upper bound

Use one global 16-vector $p$ with mass 1. For a fixed public pair, divide the normalized probabilities for outcome zero in each component at that pair into two halves, $[0,1/2]$ and $[1/2,1]$. These give four rectangles. Assign boundary components to either adjoining cell. For each cell keep the sum of the full 16-vectors of its assigned components, denoted $t$. The four $t$'s sum to $p$. Each is nonnegative and satisfies the three remaining row inequalities $q\le a_x,\ q\le b_y,\ a_x+b_y-q\le w$ at all nine pairs.

For a rectangle $[f,F]\times[g,G]$ and its matched pair put $(w,X,Y,Z)=(t_0,a_x,b_y,q_{xy})$. The interval constraints are $fw\le X\le Fw$, $gw\le Y\le Gw$. For each constituent of mass $w_i$, the matched product condition gives $Z_i/w_i=(X_i/w_i)(Y_i/w_i)$. Multiplying each of the four pairs of nonnegative distances to the rectangle edges and summing yields
$$
 gX+fY-fgw\le Z,\quad GX+FY-FGw\le Z,\qquad
 Z\le gX+FY-Fgw,\quad Z\le GX+fY-fGw .
$$
Zero-mass components can be dropped. The same argument uses integrals for a general distribution of Eve outcomes. Thus every admissible behavior is feasible in this finite linear relaxation.

Here is a rational certificate of the relaxation bound. Stack the global block, then the four cells in lexicographic order for each matched pair in row-major order. In standard notation the rows are $At=b$, $Ut\le0$, $t\ge0$, with one mass constraint and 144 component equalities. The vector $b$ has first entry 1 and all other entries zero. Minimize $c^\top t=-I(p)$. The [stored dual](dual.json) contains two sparse vectors $y,z$, indexed from zero. The [standalone verifier](verify.py) reconstructs all rows from the displayed constraints. Exact rational arithmetic gives
$$
 z\le0,\qquad c-A^\top y-U^\top z\ge0,\qquad y^\top b=-1/3 .
$$
There are 592 variable slacks, 145 equality rows and 1,260 upper inequalities. All nonzero dual weights are signed integer multiples of $1/9$. For each feasible point, $c^\top t\ge y^\top b+z^\top Ut\ge-1/3$. The constructed behavior attains equality. A numerical optimizer supplied the multipliers. Their verification uses only rational additions, multiplications and comparisons.

## A separate CHSH bound and a quantum consistency check

For any normalized nonsignaling table let $E_{xy}=1-2a_x-2b_y+4q_{xy}$. For row and column pairs $ik,jl$ write $C_{ik,jl}=E_{ij}+E_{il}+E_{kj}-E_{kl}$. Use the eight ordinary probabilities
$$
 S=P(01|00)+P(01|01)+P(01|02)+P(01|10)+P(01|11)
    +P(00|12)+P(01|20)+P(11|21).
$$
Direct expansion gives
$$
 1/3-I=S/3+\tfrac1{12}\sum_{ik,jl}(2-C_{ik,jl}),\qquad
 (ik,jl)\in\{(01,02),(01,12),(02,01),(12,01)\}.
$$
Thus $1/3$ is also the maximum over all nonsignaling boxes with every CHSH expression at most 2. That is a separate upper bound on a differently defined class. The zero-key certificate upper bound above does not assume any CHSH restrictions. The existence of three-setting violations invisible to CHSH has been known since Collins and Gisin. [Collins and Gisin, Eq. (19)](https://arxiv.org/abs/quant-ph/0306129)

The exhibited table even has an elementary obstruction to a quantum realization. In a projective realization on a pure state $\psi$, denote by $v_x,w_y$ the vectors obtained by applying the local outcome-zero projections to $\psi$. Purification and local projective dilations allow these assumptions for general binary measurements. Then $\|v_x\|^2=a_x$, $\|w_y\|^2=b_y$, and $\langle v_x,w_y\rangle=q_{xy}$. Perfect agreement at 02 gives $v_0=w_2$. Perfect disagreement at 21 gives $v_2=\psi-w_1$. Now $q_{12}=0$ gives $v_1\perp v_0$, while $a_0=q_{01}$ and $a_1=q_{11}$ give $v_0,v_1\perp v_2$. All three vectors have norm squared $1/3$, and each has inner product $1/3$ with $w_0$. Bessel's inequality requires $\|w_0\|^2\ge3(1/3)^2/(1/3)=1$, contradicting $b_0=2/3$.

The result determines the optimum for the specified certificate. Gisin's general question also allows protocols outside direct single-copy measurements with both inputs announced. It remains open in that generality. [Original question](https://arxiv.org/abs/quant-ph/0702021) · [Physics Commons PC-284](https://openrsi.foundation/openrsi-physics/#commons/p/PC-284)
