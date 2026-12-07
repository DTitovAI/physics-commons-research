# The exact optimum and unique support of LBM-D3-M9-R6-Q150

**PC-90006.** We use the instance, orbit convention and comparison score in [Walter Lehn's proposal, issue 286](https://github.com/OpenRSI-Foundation/physics-commons/issues/286). This is a finite, computer-assisted optimization proof. It uses no hypotheses on the rank of a competing rule or on the number of its shells.

## Theorem

Let $R$ be the unique real zero of
$$
 F(X)=6966404352-5738113584X+2047248980X^2-266392455X^3.
$$
Then $3.8597785836<R<3.8597785837$. The largest connected temperature ratio on the stated lattice with at most 150 velocities is exactly $R$. The unique maximizing set is the union of the sign and permutation orbits of the following 13 triples:
$$
 (0,0,0),(0,0,1),(0,0,2),(0,0,4),(0,0,6),
 (0,2,2),(0,3,3),(0,3,6),(1,1,1),(1,1,3),(2,2,2),(2,2,4),(4,4,4).
$$
It uses 145 velocities. Its feasible set is exactly $[1,R]$. Every other admissible support has ratio at most $3859/1000$. Uniqueness is for the support, without claiming uniqueness of the weights.

In fact $F'$ is everywhere negative by its discriminant and leading coefficient. The root enclosure follows by substitution into $F$ with integer arithmetic.

## Moment convention

Order the 84 triples $0\le a\le b\le c\le6$ lexicographically, starting at index zero. For each orbit $j$ let $A_j$ be its column of sums of the monomials with exponents
$$
 000,\ 200,\ 400,\ 220,\ 600,\ 420,\ 222,\ 800,\ 620,\ 440,\ 422
$$
in that order. Each velocity in orbit $j$ has weight $w_j$. Write $q_j=(A_j)_0$ for its number of velocities. By symmetry feasibility is precisely
$$
 \sum_j A_j w_j=\mu(T),\qquad
 \mu(T)=(1,T,3T^2,T^2,15T^3,3T^3,T^3,105T^4,15T^4,9T^4,3T^4)^t ,
$$
with nonnegative weights zero outside the support. In particular the 11 rows fix all components through total degree eight and symmetry kills the odd moments. Only the support must be common across temperatures.

## 1. Feasibility of the whole interval

In [the construction](submission/submission.json) the six listed bases refer to zero-based positions in its 13-shell list. The ordered endpoints are
$$
 1,\ \xi,\ 3/2,\ 9/4,\ 49/20,\ 7/2,\ R,
$$
where $\xi$ is the root in $(1.1435,1.1436)$ of
$$
 Z(X)=20736-80208X+96124X^2-36589X^3 .
$$
On each segment set all weights off the given basis equal to zero. Solve the square system on the basis against the five coefficient columns of $\mu(T)$ over the rationals. All six matrices are nonsingular. Their 66 weights are polynomials of degree at most four.

Two checks are supplied. The proposer’s unmodified checker validates consistency and nonnegativity by exact algebraic endpoints and Sturm sequences. Independently, [attain.py](attain.py) solves the systems anew and verifies every coefficient identity. In the first two bases respectively, the weights in zero-based positions 3 and 9 are positive multiples of $TZ(T)$ and $-TZ(T)$. The weight in position 6 of the last basis is a positive multiple of $TF(T)$. For $Z$ one checks its signs on $[1,1.1435]$ and $[1.1436,3/2]$, and monotone decrease on the small isolating bracket. The remaining weights are nonnegative even on the rationally enlarged segments, using the lower end of each left bracket and upper end of each right bracket. The elementary sign test used here expands
$$
 (1+u)^n p\left(\frac{a+bu}{1+u}\right)
$$
for $n\ge\deg p$. Nonnegative coefficients prove $p\ge0$ on $[a,b]$ by $u\ge0$ and continuity. The verifier can subdivide rational intervals as needed. Thus all endpoints are included. This proves the lower bound without any interpolation of sampled feasible weights.

## 2. A finite cover of every potentially competitive interval

Every feasible temperature satisfies $0.697<T<4.336$. For integer $|x|\le6$,
$$
 x^2(x^2-1)(x^2-4)(x^2-9)\ge0,\qquad
 x^2(x^2-4)(x^2-9)(x^2-36)\le0 .
$$
Apply the Gaussian moments, dividing respectively by $3T$ and $T$ for $T>0$. This gives
$$
 35T^3-70T^2+49T-12\ge0,\qquad
 105T^3-735T^2+1512T-1296\le0 .
$$
The first cubic is strictly increasing and negative at 0.697. The second is positive at 4.336 with positive first and second derivatives there and thereafter.

Suppose a closed interval $[l,h]$ has one common support and $h/l\ge3859/1000$. Then $0.697<l<1.124$, since $1.124\cdot3.859>4.336$. In units of $1/1000$, partition that range at
$$
 697,745,805,870,935,968,990,1005,1020,1040,1075,1105,1124.
$$
For adjacent integers $a,b$ with $a\le1000l\le b$, every temperature $t/1000$ with
$$
 b\le t\le\lfloor3859a/1000\rfloor
$$
must be feasible. This follows from connectedness, since $t/1000\ge l$ and $t/1000\le3.859a/1000\le h$. For each box the verifier checks the indicated inequalities for every integer probe in its file. It only uses these temperatures as **necessary** conditions.

## 3. Certificate inequality for a group of supports

Represent the support by $z_j\in\{0,1\}$ and its cost by $Q=\sum_j q_j z_j$. Within a group, $I$ denotes the indices fixed present, $O$ those fixed absent and $D$ the undecided ones. The feasible weights $w_{ij}$ may vary arbitrarily across the probe temperatures $T_i$.

First obtain a separate rigorous cap $U_{ij}$ on each weight. The certificate gives a row $v$ for each pair $i,j$. Check $v A_k\ge0$ for every column, $v A_j>0$ and $v\mu(T_i)\ge0$. Multiplying the moment system by $v$ proves
$$
 0\le w_{ij}\le U_{ij}z_j,\qquad
 U_{ij}=10^{-24}\left\lceil10^{24}\frac{v\mu(T_i)}{v A_j}\right\rceil .
$$
This bound holds irrespective of all other temperatures and of the choice of support.

At a price leaf take the supplied real rows $y_i$ (integers divided by $10^{20}$), with no sign restriction on their entries. Form
$$
 L=\sum_i y_i\mu(T_i),\qquad d_j=\sum_i U_{ij}\max(0,y_i A_j)-q_j.
$$
Any feasible choice must obey
$$
 L=\sum_{ij}(y_i A_j)w_{ij}
 \le Q+\sum_j d_j z_j
 \le Q+\sum_{j\in I} d_j+\sum_{j\in D}\max(0,d_j).
$$
The checked strict inequality $L-\sum_{I}d_j-\sum_D\max(0,d_j)>150$ rules out the entire group. In particular the contribution of a fixed present index retains its sign. The verification multiplies throughout by $10^{44}$ and uses integers. A floating point linear optimizer suggested the rows but no numerical tolerance or assertion of LP optimality enters this proof.

## 4. Endpoint inequalities and uniqueness

Two more rows, in the stated monomial order, are
$$
 v_-=(0,0,0,0,0,-12,12,0,1,2,-3)
$$
and
$$
\begin{aligned}
 v_+={}&(0,13932808704,-4741025184,2746848384,338644656,\\
 &-63390880,-794999240,-6047226,6759501,-17949785,54109790).
\end{aligned}
$$
Their Gaussian expectations are $24T^3(T-1)$ and $2TF(T)$. At each endpoint leaf the verifier checks both rows are nonnegative on every column still possible. This includes every index in $I$ and all $j\in D$ for which $q_j+\sum_{k\in I}q_k\le150$. Nonnegative weights then force $1\le T\le R$ for every feasible positive temperature on such a support. In particular no such interval has ratio above $R$.

For ratio at least $3.859$ such a leaf is relevant only if the box of $l$ intersects $[1,3.860/3.859]$. At each relevant endpoint leaf the mandatory indices equal
$$
 \{0,1,2,4,6,13,18,21,28,30,49,51,74\}
$$
and no undecided index fits in the remaining budget. This is exactly the construction of section 1. Both endpoint rows are therefore nonnegative on that construction. Sections 1 and 4 give its full feasible set. No other support can realize even a single interval with ratio at least 3.859, so its supremum is at most 3.859.

## 5. Exhaustion and independent replay

Each file `box<b>-<last probe>.json.gz` stores the probe list `ts`, the cap vectors `caps`, the price rows `leaves` and a tree. An internal node `[j,left,right]` tests an undecided index, with both absence and presence recursively verified. The root fixes no indices. A null node requires mandatory cost above 150. A negative integer $-k$ points to price entry $k-1$ using zero-based positions. The string `endpoints` invokes section 4. No other terminal is accepted. This proves exhaustiveness by induction, including rank-deficient and small sets.

[verify.py](verify.py) checks 12 boxes, 7,392 cap witnesses and 14,619 terminal cases. There are 14,145 price exclusions, 464 direct budget exclusions and 10 endpoint cases. Exactly one endpoint case can meet the competitive interval requirement. [audit.py](audit.py) provides a second implementation of the upper certificate checks. It builds the moment matrix by looping directly over all 2,197 velocities, uses a different upper rounding at $10^{-30}$, reconstructs interval coverage from probe extrema and traverses the trees with an explicit stack. The stored files are data, with no executable payload required from the generator.

The proof uses the fixed radius, degree, symmetry, allowed zero weights, budget and connected-interval objective of PC-90006. It gives no universal thermal bound for other velocity budgets or quadrature orders.
