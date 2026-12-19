# Continuous families for six, seven and nine parties

We use the local dimension test and the graph notation of [the main argument](proof.md). In each construction the inequivalence statement refers to arbitrary local unitaries on the full physical sites. The auxiliary splitting of a site does not restrict that action.

## 1. A controlled product construction

Suppose there are AMEs $\alpha,\beta$ on the same $N\ge4$ parties of local sizes $r,s\ge2$ respectively. Their sitewise product is AME of size $rs$. Write the first factor as
$$
 |\alpha\rangle=r^{-1/2}\sum_{a=0}^{r-1}|a\rangle_1|\alpha_a\rangle.
$$
For each $a>0$ and each $j>1$ independently choose $U_{a,j}\in SU(s)$ and put $U_{0,j}=I$. Replace $|\beta\rangle$ in branch $a$ by $(I\otimes\bigotimes_{j>1}U_{a,j})|\beta\rangle$.

For any small retained set containing site 1, the off-diagonal branch terms vanish because the reduced state of $\alpha$ is the identity divided by dimension, which has zero off-diagonal blocks at site 1. In each diagonal term the reduced state in the second factor is unchanged. When site 1 is traced out the distinct branches disappear immediately and each second-factor marginal is again unchanged. Thus all choices are AME.

At the identity, variations after subtracting local terms have generators
$$
 (|a\rangle\langle a|-I/r)_1^{(r)}\otimes H_j^{(s)},\qquad
 a>0,\quad j>1,\quad H_j=H_j^*,\quad\operatorname{tr}H_j=0.
$$
On the product vector these directions are independent and orthogonal to the entire local tangent. Indeed the Gram factors are single-site Hilbert–Schmidt products within each layer, with zero cross terms at different sites by two-uniformity. The $r-1$ centered projectors are independent. A general one-site generator on the grouped system is a sum of products at the same site, so at least one of the traceless factors at the two different sites has zero pairing with it. This proves a patch of dimension
$$
 (N-1)(r-1)(s^2-1)
$$
up to finite identifications. In particular a composite size with such parent states cannot answer T5 affirmatively.

**Six parties, size six.** Explicit parents are the binary graph with rows
$$
 010011,\ 100101,\ 000111,\ 011010,\ 101100,\ 111000
$$
and the ternary circulant $001110$. All balanced cross matrices have rank three in their respective fields. The construction gives 40 parameters with $r=2,s=3$.

One can also compute the full first-order dimension at the product. A basis of errors on the six-level systems is given by binary and ternary products. On each triple each factor has exactly one lift of every syndrome when smaller supports are included, by the invertible cut. In the paired coefficient equation (1) of the main argument the phase is the product of a binary and a ternary root of unity. It is constant over triples exactly when both phases are constant since their orders are coprime. Including zero, the individual singleton counts are 19 and 49 by [the exact checks](check.py). Thus the real linearized kernel has dimension $19\cdot49=931$, of which $1+6(36-1)=211$ directions are local. The remaining 720 are spanned by genuine curve directions: use any traceless Hermitian on a qubit and any traceless Hermitian on a qutrit at a different site. Their tensor products give $6\cdot5\cdot3\cdot8$ independent directions by the same Gram calculation. Diagonalize the qubit generator to place each such one-parameter group in the controlled construction up to local factors. We claim no simultaneous 720-dimensional family.

## 2. Seven parties, sizes four and five

Here are small exact certificates for condition (2) in [the main argument](proof.md). In $\mathbb F_4$ use $0,1,2,3=0,1,u,1+u$ in that order, $u^2=u+1$. Take the symmetric matrix with rows
$$
 0110222,\ 1021033,\ 1200130,\ 0100231,\ 2012023,\ 2333202,\ 2301320.
$$
Take $H$ to be the binary span of $2030303$ and $1121032$. In $\mathbb F_5$ take the circulant $0011110$ (the odd-size graph used by [Shi et al.](https://arxiv.org/abs/2608.01011)) and the span over $\mathbb F_5$ of $3401223$.

To check (2), for each triple $S$ enumerate the nonzero $a$ supported on $S$, allowing zeros within it. Put $J=S^c$. The vector $(\Gamma a)_J$ must be nonzero and, if it is in the projection $H_J$, $\operatorname{Tr}(a\cdot h)$ must vanish for every generator $h$. The sign in the projected membership is immaterial since $H$ is additive. For $a=0$ the pairing vanishes directly. To exclude one-site syndromes check that no nonzero $h$ agrees off one position with any scalar multiple of the corresponding graph column. The [program](check.py) checks each condition, with 41 and 8 incidences respectively of projected membership for nonzero $a$ counted over triples. This yields patches of dimensions three and four.

## 3. Seven parties with $d=2q$, $q\ge3$ odd

We give the uniform verification because this range need not have factor AMEs. It uses [Shi et al., Eqs. (2), (7)–(14), (22)–(31)](https://arxiv.org/abs/2608.01011) and [Pandya, Section V](https://arxiv.org/abs/2612.00509) on free branch phases. In particular we do not claim the six-level branch deformation as new.

Use the binary linear space $C$ generated by $1011100,1110010,0111001$, and $D=C+\langle\mathbf1\rangle$. Each $z\in D$ has a unique expression $z=u+a\mathbf1$ for $u\in C$, $a\in\{0,1\}$. On seven $q$-level sites take the graph state $G$ of the circulant $\Gamma=0011110$ using the ordinary character of $\mathbb Z/q$. Set $c=(1,-1,1,0,0,0,0)$. Use arbitrary phases $\theta_z$ in
$$
 \frac14\sum_{z\in D} e^{i\theta_z}|z\rangle\otimes Z(ac)|G\rangle .
$$
Each triple of graph columns on the complementary rows has a minor of determinant $\pm1$ or $\pm2$, so gives a uniform marginal for every odd $q$. The binary triple labels occur twice each. Distinct words surviving a complementary binary trace must differ precisely on a line $S=t+\{0,1,3\}$ because these are the weight-three words of $D$ and its minimum weight is three. Such a difference switches $a$. For the odd factor, the cross block vanishes unless $\pm c_{S^c}$ lies in the image of $\Gamma_{S^c,S}$ by summing characters. But the corresponding shift of $(0,0,1,0,0,-1,1)$ is supported on $S^c$, annihilates those columns and pairs with $c$ to give $\pm1$ or $\pm2$. Thus there is no surviving cross term.

The 16 branch phases give 16 independent real directions. Project one-site actions onto the span of the normalized branches. Off-diagonal entries vanish by the binary distance. Diagonal entries depend only on the binary bit at that site since the odd one-site reduction is uniform. Their real Hermitian diagonal span has dimension at most eight (constant and seven bits). Therefore at least eight independent directions remain modulo LU, and a transverse subpatch gives continuum cardinality. The finite binary and integer tests above are in [check.py](check.py).

## 4. Filling out the dimensions

For a prime power $d\ge7$, use the words obtained by evaluating degree-at-most-two polynomials at $N=6$ or 7 distinct field elements. For $N=6,d=5$ use the five finite points and the leading coefficient. For $N=6,d=4$ use the four finite points, the leading coefficient and the coefficient of $x$. These last six linear forms have every three independent. For two finite points plus the coefficient of $x$, this uses injectivity of squaring in characteristic two, and the other cases follow by interpolation. In each case any triple specifies the word and distinct words differ on at least four positions. Equal amplitudes with arbitrary phases are AME. There are $d^3$ phase directions. One-site generators project into the real diagonal span of dimension at most $1+N(d-1)$ by the distance argument. The difference is positive. This recovers the standard orthogonal array construction, cf. [Ramadas and Lakshminarayan](https://arxiv.org/abs/2411.04096).

For six parties the remaining prime-power factors 2 and 3 have parents from Section 1, hence every size with at least two different prime factors is covered by repeated products and the controlled construction. For seven parties use the ternary circulant $0022220$ at size three, Section 2 at four and five, and the evaluation construction at prime powers at least seven. A size $2q$ for odd $q>1$ is covered by Section 3. Every remaining composite size with at least two prime factors can be grouped into factors at least three admitting AMEs, so Section 1 applies. This proves continuum cardinality at both lengths for all $d\ge4$.

## 5. Projection of any even parent

Project one party of an AME on $2m$ parties, $m\ge3$, onto an arbitrary ray. Expanding that party in a basis gives $d$ orthonormal normalized conditional vectors. Their span consists entirely of AMEs on $2m-1$ parties. Indeed the parent marginal on the removed site and any $m-1$ others is a scalar identity, so the diagonal reductions agree and cross reductions vanish. For the same reason every one-site traceless operator on the remaining parties has zero compression to this span. Thus a local patch of its complex projective space, using normalized representatives with one fixed phase, has $2(d-1)$ independent real directions transverse to local unitaries. This proves continuum cardinality for the odd length whenever such a parent exists.

For nine qutrits one may take the ten-qutrit graph with first row $0012111210$ from [Danielsen, Section 7](https://arxiv.org/abs/0801.3773). The [program](check.py) checks all 252 five-site cuts. This supplies a four-parameter patch. This implication does not use an eight-qutrit or an eight-ququart parent.
