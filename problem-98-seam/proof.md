# A bulk fragment and a three-layer overlap in the orthogonal-dimer stack

Denis Titov, independent researcher. Written partial result, 11 December 2026. AI-assisted mathematical work on Physics Commons Problem 98.

## Result

Let $g=J'/J$ and $h=J''/J$, with $J>0$. On every periodic box with three even physical sides at least four, the product of the dimer singlets is the unique ground state throughout
$$
0\le g\le 0.615783,\qquad 0\le h\le 0.09 .
$$
The excitation gap is at least $10^{-6}J$, uniformly in the box. The preceding result gave $0.615758$ with a strictly positive gap. Its unrounded interpolation reached $5049622257/8200654600=0.61575843677\ldots$ with zero certified gap there. The new endpoint exceeds both. The registered target is $g=0.63,\ h=0.09$. The status at that point remains open. [Preceding issue and materials](https://github.com/OpenRSI-Foundation/physics-commons/issues/277) · [Registered problem](https://openrsi.foundation/openrsi-physics/#task-frontier-ortho-dimer-3d)

The same calculation gives a bound on how far this particular family of proofs can go. With the old bulk operator fixed and all the face and site coefficients specified below allowed to range freely, both local operators can be positive only if $g<0.615789258683$ at $h=0.09$. This is a statement about which decompositions are possible. Determining where the ground state changes requires a separate argument.

## Translated operator identity

Write $T_i=S_{i,1}+S_{i,2}$, $Q_i=T_i^2/2$, and $D=\sum_iQ_i$. The energy relative to the dimer product in units of $J$ is $K(g,h)=D+gB+hV$. There are two outgoing planar triangles $T_i\cdot S_{j,\alpha}$ per dimer and one vertical exchange $T_i\cdot T_j$ per vertical bond. Use the even translations and the 32 period-cell symmetries with the positive normalization $4/32$ of the preceding certificate. Denote this sum by $\mathcal A$. It sends a single $Q_i$ to $D$ and a single directed triangle to $B/2$. The spatial identities are checked by expansion on the physical spin sites. [Orbit calculation](cells.py) · [Earlier twenty-spin template and its derivation](https://github.com/DTitovAI/physics-commons-research/tree/71702b5bd55a41e5dfeec3210516b2e32028329a/problem-98-refinement)

Use its rational twenty-spin bulk fragment $M_0$, with nine full dimers, two additional spins and its previously fixed zero-sum terms. Remove the prior triplet penalty. Then $\mathcal A M_0=K(t,h)$, for $t=153951/250000=0.615804$ and $h=9/100$. The second fragment has six dimers in two adjacent columns $A,B$ and three layers $0,1,2$. The directed triangles there are $P_0:A_0\to B_0,\ P_1:B_1\to A_1,\ P_2:A_2\to B_2$. All three act on the actual spin at the tip.

A face has four dimers in the order $(a,b,c,d)$. Define $F$ to have an arbitrary real diagonal value for each of the 15 nonempty triplet-occupation patterns and zero for the all-singlet pattern. Add independent real coefficients for the two directed triangles $a\to b,\ d\to c$ and the six exchanges $T_i\cdot T_j$ on $ac,bd,ab,cd,ad,bc$. Use two ordered faces in the bulk, respectively above the in-plane ordered pairs $(0,0),(1,0)$ and $(0,-1),(0,0)$ in dimer-centre coordinates. Their third and fourth dimers lie directly above their first and second dimers. In the smaller fragment use the orderings $(A_0,B_0,A_1,B_1)$ and $(A_2,B_2,A_1,B_1)$. For each of the four ordered faces, one symmetry and an even translation map the entire first face to it. Thus arbitrary functions of all four occupations, as well as the individual exchanges, have the same orbit sum. This check also identifies which physical end of each dimer serves as tip. The smaller fragment has coordinate span at most two along every physical axis after every symmetry. The earlier periodic-embedding check covers the bulk fragment. This yields the identity on all the stated tori, including those with unequal sides.

For $\delta=g-t$ and real $y_0,\ldots,y_8$, set
$$
 M=M_0+\sum_{i=0}^{8} y_i Q_i+\tfrac12(F_1+F_2),\qquad
 L=\tfrac{2\delta}{3}(P_0+P_1+P_2)-\tfrac12(F_{01}+F_{21}).
$$
Taking the orbit sum gives $\mathcal A(M+L)=K(g,h)+(\sum_i y_i)D$.

## A rational positive pair

Take $g=615783/10^6$, $\lambda=1/50000$, and the nine numerators
$$
 10^9 y=(2233,-2507,4128,-6,-509,9817,-8613,505,-6048).
$$
Their sum in the original units is $-10^{-6}$. For the ordered face take
$$
 (a_0,b_0,a_1,b_1,p,q,v_A,v_B)
  =(5701,344,1502,9074,1263,4546,4254,4746)/100000 .
$$
For an occupation vector $n$ set its diagonal to $-\lambda(a_0n_a+b_0n_b+a_1n_c+b_1n_d)$. The two triangle coefficients are $4\delta/3-\lambda p,\ 2\delta/3-\lambda q$, and the vertical coefficients are $-\lambda v_A,\ -\lambda v_B$. Set the other four exchange coefficients to zero.

For these coefficients $L=\lambda L_*$. Writing $U_{\alpha,ij}=T_{\alpha i}\cdot T_{\alpha j}$, its explicit operator is
$$
\begin{split}
 L_*={}&a_0(Q_{A0}+Q_{A2})/2+b_0(Q_{B0}+Q_{B2})/2+a_1Q_{A1}+b_1Q_{B1}\\
 &+p(P_0+P_2)/2+qP_1\\
 &+v_A(U_{A,01}+U_{A,12})/2+v_B(U_{B,01}+U_{B,12})/2 .
\end{split}
$$
The verifier checks this matrix identity over the rationals in all sixteen smaller sectors. The input and output files specify every coefficient and integer verification margin. Spin rotation invariance permits testing the zero-magnetization sector because an even number of physical spin-half particles has integer total spin. Splitting by the conserved dimer occupations and simultaneous spin reversal gives sixteen matrices per fragment. Their nonvacuum orders sum to 923 and 184,754 respectively. The vacuum columns vanish. For the bulk parent this uses direct singlet reduction of its Pauli words, and every added exchange kills a dimer singlet at its source or at one of its total-spin factors. The diagonal terms vanish on this subspace. [Certificate construction and replay](verify_join.py) · [Verification record](joint-certificate.json)

For the smaller matrices the coefficients of $\det(xI+L_*)$, after positive integer scaling in the orthogonal basis, are nonnegative and their constant terms are positive. A real symmetric matrix with these signs has positive eigenvalues since this polynomial is positive for every $x\ge0$. A second calculation builds a $924\times924$ matrix directly in the physical spin-z basis using $S_i\cdot S_j=\tfrac12\mathrm{Swap}_{ij}-\tfrac14 I$. Its value on the explicit singlet product is zero. After adding its rank-one singlet projector it has an exact positive Gram certificate. The trace and the trace of the square before this addition agree as rational numbers with the ones computed in the dimer basis. [Physical-basis replay](audit_seam.py) · [Cross-check values](physical-check.json)

For the bulk, take the integer matrix $A$ in each sector and a dyadic grid $2^k$. Floating Cholesky steps propose a factor $C+R/256$ with integer entries $C,R$. Exact products test the remainder $2^k A-(C+R/256)(C+R/256)^\mathsf T$. At most two rational dot products are rounded down per entry in producing its recorded value. The exact entry differs from the recorded value by at most two, so the smallest recorded diagonal-dominance margin less $2n$ is a rigorous lower bound in order $n$. The replay requires this corrected margin to be positive in every block. The two-limb arithmetic checks its integer ranges. The direct control compares signed cross-products with arbitrary-precision multiplication and tests both a positive and an indefinite input. [Integer residual verifier](fine_gram.py)

All sixteen bulk blocks passed. The two largest have order 37,037 each. The smallest corrected row margin over the sixteen blocks was 47,895,577,538 in the corresponding integer-grid units. A separate run reconstructed all 32 matrices from the physical input and compared their hashes. [Reconstruction](rebuild.py) · [Reconstruction record](reconstruction.json)

Thus $K(g,h)\succeq10^{-6}D$ at the quoted upper corner of the rectangle. At $g=0$ the vertical pair bound $T_i\cdot T_j\succeq-(Q_i+Q_j)$ gives $K(0,h)\succeq(1-2h)D$. Convex interpolation gives the same $10^{-6}D$ bound for intermediate $g$ at $h=0.09$. Average the identity and rotations by $\pi$ around the three coordinate axes on all odd layers. This removes the vertical exchange, preserves the in-plane terms and $D$, and is compatible with every even vertical period. Interpolate in $h$. The $Q_i$ act on disjoint dimers, so the kernel of $D$ consists of the one singlet product and $D\succeq I$ on its orthogonal complement. This proves uniqueness and the uniform gap.

The final choice has an additional direct orbit check. Its face-occupation term is linear. Consequently both the bulk correction and $L_*$ can also be constructed from physical two-spin operators before any spin-sector reduction. There are 88 and 85 Pauli words respectively, including their scalars. After translation the correction is exactly $-21B/10^6-D/10^6$, as required at $t=0.615804$. This test also separately recovers the orbit of each of the nine single-dimer projectors. [Pauli reconstruction](check_orbits.py) · [Exact coefficients](orbit-check.json)

## A second comparison using a three-layer column

The same fixed bulk template has a separate scalar estimate $K(t,0.09)\succeq-\sigma D$ with $\sigma=81/2000000$. For this check, add $\sigma/9$ times each of its nine projectors, regenerate the physical identity and certify all sixteen blocks by integer Gram residuals. [Bulk-charge replay](verify_charge.py) · [Bulk-charge record](charge-certificate.json)

For a second comparison point, take one vertical column of three central dimers. In each layer couple its total spin to the sum of the two spin-half tips of its outgoing planar triangles. Write the onsite coefficients on each end and on the middle as $0.0453,\ 0.11347$, the corresponding planar coefficients as $0.0028,\ 0.05673$, and the coefficient of each consecutive central vertical bond as $0.045$. These local coefficients are nonnegative, and the resulting operator is positive semidefinite. To check the latter, fix the three central singlet/triplet occupations. Every active centre is spin one. A pair of tips has spin zero or one. Taking a normalized partial trace over any spin-one tip pair removes its linear spin operator and proves the same bound with that tip pair in the spin-zero sector. It therefore suffices to test spin-one tip pairs at all occupied centres. The seven nonempty occupation patterns give integer characteristic polynomials of orders at most 141 with positive constant and nonnegative coefficients. The empty pattern gives zero.

Summing the translated columns gives $K(q,0.09)\succeq cD$, where $q=2(0.0028)+0.05673=0.06233$ and $c=1-2(0.0453)-0.11347=0.79593$. Interpolating with the bulk-charge bound gives a gap of $266979J/221389600000$ at $g=0.615775$ and reaches zero at $32675960139/53064700000=0.6157758385\ldots$. This weaker endpoint shares the same bulk template and gives a check on the scale of the improvement. [Spin algebra and interpolation](star_window.py) · [Exact comparison](column-certificate.json)

## Upper bound for the fixed transfer family

Suppose $M,L$ are positive for some choice of the nine charges, all 15 diagonal values, all eight exchange coefficients and some $\delta$, with $\sum_i y_i\le0$. Increasing one on-site charge brings the sum to zero while preserving positivity. Eliminate $y_8$ using this equality. For each of 32 explicitly specified nonzero integer vectors, positivity implies
$$
 b_i+r_i\cdot z\ge0.
$$
Here $z$ contains 31 free charges and face coefficients followed by $\delta$. Each expectation is divided by that vector's positive expectation of the mean of the local triplet projectors. The verifier forms the rational columns from physical inputs. It solves for nonnegative multipliers $s_i$, then checks all 32 equalities in $\sum_i s_i r_i=(0,\ldots,0,-1)$ exactly. Consequently $g\le t+\sum_i s_i b_i$. The rational number on the right lies strictly between $0.615789258682$ and $0.615789258683$. No bounds were imposed on any of the individual coefficients. A different bulk template, further face operators or a different fragment geometry falls outside this result. [Integer vectors](ceiling-vectors.npz) · [Exact multiplier calculation](verify_ceiling.py) · [Verified interval](ceiling-certificate.json)

### Exchange conditioned on the other two dimers

For each one of the eight exchanges on a face, let $u,v$ denote the two dimers outside its endpoints. Allow its coefficient to be any real function of the pair of occupations $(Q_u,Q_v)$. Equivalently, add the three fields $Q_u E,\ Q_v E,\ Q_uQ_v E$ for that exchange $E$. All these products are Hermitian since the spectator projectors commute with the exchange. All 24 new coefficients are free and independent. The ordered-face identity still cancels each transferred operator in the lattice sum.

There is a separate certificate using 56 integer test vectors. After eliminating the last on-site charge it cancels the coefficients of 55 independent variables and leaves coefficient $-1$ on $\delta$. Its rational upper bound also lies between $0.615789258682$ and $0.615789258683$. The old 32-vector functional by itself has a nonzero imbalance on each of four separately tested spectator fields, so the extended claim needs its own multipliers. Both are bounds for the specified fixed bulk template. [56-vector input](conditioned-vectors.npz) · [Physical matrices and rational multipliers](probe_exchange.py) · [Extended verification record](conditioned-ceiling.json)

### Varying internal four-dimer terms

There is a quantitative test for adjusting the previously fixed bulk. Form every connected four-dimer subset of its nine dimers that spans both layers and at least three distinct horizontal anchors. Connectivity here uses nearest neighbours along the three dimer-centre coordinate axes. Let $Q_S=\prod_{i\in S}Q_i$. Enumerate the 27 unordered pairs $S,S'$ of these subsets that have identical physical-lattice orbits. Each difference $X=Q_S-Q_{S'}$ has zero translated sum. Attach any coefficients $\kappa_X$ to these bulk corrections, keeping the fully conditioned face family above.

The same 56 positive multipliers now give $g\le U+\sum_X\kappa_X d_X$, where $U<0.615789258683$. Only the bulk test vectors contribute to the $d_X$. All triplet occupations are diagonal, so the program obtains each expectation by summing integer squared amplitudes with their basis norms. The physical dimer-centre ordering maps to matrix sites $(2,5,1,6,7,3,4,0,8)$. The largest $|d_X|$ lies between 0.1031908635 and 0.1031908636. The coordinate sets of its positive difference are $(1,4,6,8)$ and $(0,5,6,7)$. This functional gives the necessary condition $\sum_X|\kappa_X|>0.137713173685$ at $g=0.63$. These values correct the coordinate mapping in the original issue 502 material. A subsequent certificate cancels all 27 corrections at once. [Correction and upper bound](../problem-98-four-dimer/proof.md#correction-to-the-internal-field-calculation-in-issue-502) · [Enumeration, orbits and witness evaluation](next_bulk.py) · [Coordinates and exact check](internal-field.json)

## Reproduction

Use Python 3.12 with NumPy, SciPy and python-flint. Retain the pinned earlier verification directories in the adjacent public layout or dated workspace layout used by cells.py. Run with Python assertions enabled. The scratch directory for the bulk factor should have at least 6 GiB free. Run the following from this directory.

~~~sh
python -B audit_seam.py /tmp/dimer-physical.json
python -B check_orbits.py /tmp/dimer-orbit.json
python -B verify_ceiling.py /tmp/dimer-ceiling.json
python -B probe_exchange.py /tmp/dimer-conditioned.json --extended conditioned-vectors.npz
python -B next_bulk.py /tmp/dimer-internal.json
python -B verify_join.py /tmp/dimer-pair.json --scratch /tmp
python -B rebuild.py /tmp/dimer-pair.json /tmp/dimer-reconstruction.json
python -B verify_charge.py /tmp/dimer-charge.json --scratch /tmp
python -B star_window.py /tmp/dimer-column.json /tmp/dimer-charge.json
~~~

The random and numerical search did not enter any acceptance test. These are local mathematical checks. The separate benchmark's official program has not scored this iteration.

