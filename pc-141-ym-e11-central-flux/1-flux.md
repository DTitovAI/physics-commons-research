# 1. A comparison using three spatial reflections

## Setting

Let $\widetilde G$ be a compact group and $K$ a finite subgroup of its centre, of order $q$. Use a four-dimensional periodic hypercubic lattice, with even periods at least four, product probability Haar measure on links and the same strictly positive continuous plaquette weight $W$ on each face. Require $W$ to be a class function with $W(g)=W(g^{-1})$. This includes Wilson weights. Let $U_p$ denote oriented curvature and $b$ a multiplicative $K$-valued plaquette cochain. Set

$$
 Z_b(X)=\int X(U)\prod_p W(b_pU_p)\,dU .
$$

Flat means that the oriented product of $b_p$ around every elementary cube is one. No flatness of $U$ is imposed. Observables are complex functions of quotient links, lifted to the cover. In particular they are invariant under separate $K$ shifts on every link. Assume boundedness at each cutoff. No uniform bound is required.

Changing links by a central cochain changes $b$ by a coboundary, so $Z_b(X)$ for flat $b$ depends only on the six fluxes $a_{ij}\in K$, $i<j$. To see completeness, the product cell structure of four circles gives one independent degree-two generator for each pair of circles in cohomology with coefficients in $K$. Indeed contract a spanning tree on each circle, leaving one vertex and one edge with zero cellular boundary, then take the product. The six evaluations are products on coordinate two-tori. A representative places $a_{ij}$ on $ij$ faces with $x_i=c_i,\ x_j=c_j$ and is trivial elsewhere on those faces. This works also for noncyclic $K$. All classes have the same number of flat cochain representatives.

Write $Z_0$ for the untwisted integral, $N$ for the **average of unnormalized integrals** over the $q^6$ classes and $\mu_0,\mu_f$ for $Z_0,N$ divided by their respective values on 1. This is a positive, equal-prior sum with no discrete theta phase. It is exactly the quotient of sums obtained by summing flat face variables. Averages of separately normalized twisted laws would be different.

## Theorem 1

Choose site-reflection planes in spatial directions 1, 2, 3. Each has a parallel partner half a period away. Let $F$ be supported strictly inside the intersection of the three chosen half-slabs. Reflection $\Theta_i$ reflects oriented links and conjugates values. Define $R_i F=(\Theta_i F)F$ and $R=R_3 R_2 R_1$. Write $c=Z_0(1)/N(1)$. Then

$$
 1\le c\le q^6,\qquad
 |\mu_f(F)|^8\le \mu_f(R F)\le c\,\mu_0(R F).                     \tag{1}
$$

In particular for any complex $u$,

$$
 |\mu_f(F)-u|\le c^{1/8}\,\mu_0(R(F-u))^{1/8}.                    \tag{2}
$$

All eight factors in the right hand side can be kept on disjoint physical supports. The exponent and constant here are bounds, with no assertion of optimality. For $K=\mathbb Z_3$ the worst prefactor is $729^{1/8}=3^{3/4}$.

## Proof at a single cut

For a subset $I$ of flux pairs average exactly those entries freely and put the others at identity, calling this unnormalized integral $N_I$. At direction $i$ split $I$ into pairs $J$ not involving $i$ and the remaining pairs. First fix the fluxes in $J$. Their representative is independent of $x_i$. It is unchanged under reflection in $i$ since its faces are tangential.

Put the other seams on the last step of the returning half, next to the cut at coordinate zero. This choice is legitimate separately for every cut by invariance of the observables. Fix the two tangential boundary link configurations $A,B$ at the cuts. With no normal twists, integrate each half separately. Assign half the weight of each boundary face to each half by taking its positive square root. Let $v_F(A,B)$ be the outgoing half integral with insertion $F$, including those roots. The returning half with reflected insertion $\Theta_i H$ gives $\overline{v_H(A,B)}$. Orientation reversal on normal plaquettes uses the class and inversion symmetries. The links normal to the planes belong to the respective halves. There is no shared normal link.

A normal flux $a_{ij}$ changes the returning half to $\overline{v_H(S_a A,B)}$. Here $S_a$ multiplies all boundary links parallel to $j$ on the cut $x_j=c_j$ in $A$ by $a_{ij}$ or its inverse according to orientation. Indeed each crossing $ij$ face in the last layer contains just one such boundary link, and on tangential faces the two shifts cancel. Boundary square roots are unchanged. Shifts for distinct $j$ commute. This proves the formula by substitution, including simultaneous normal fluxes and any fixed tangential fluxes.

In the boundary $L^2(dA\,dB)$ the shifts preserve Haar measure. Their uniform average $P$ is an orthogonal projection by the finite group law. The integral of $(\Theta_i H)F$ averaged over normal fluxes is $\langle Pv_H,Pv_F\rangle$, with inner product linear in the second slot. The same integral with normal fluxes suppressed is $\langle v_H,v_F\rangle$. Thus after averaging also in $J$, the reflected form is positive and

$$
 0\le N_I(R_iF)\le N_J(R_iF),\qquad
 |N_I(F)|^2\le N_I(1)N_I(R_iF).                                   \tag{3}
$$

The contraction is a statement about a reflected square and an average. A single nontrivial shift is generally not positive.

## Iteration

Use the second inequality of (3) three times **keeping all fluxes** and normalizing by the same $N(1)$. Earlier reflections leave support in the permitted halves for later directions. This proves the first moment bound in (1). The spatial reflections commute, and $R_i R_j F=R_j R_i F$ for different axes by pointwise multiplication. Consequently $RF$ is a reflected square for each chosen cut. Apply the first inequality successively to this very same product, erasing all pairs involving 1, then 2, then 3. No pair can remain since time is the only unused direction. The same argument for 1 gives $N(1)\le Z_0(1)$, while the untwisted summand gives $N(1)\ge q^{-6}Z_0(1)$. This proves (1) and (2).

A useful separate version applies to **one** flux assignment $a$. Before averaging, use Cauchy–Schwarz with a unitary boundary shift and $H=1$. This gives $|Z_a(F)|^2\le Z_{a'}(1)Z_{a'}(R_i F)$ where $a'$ drops the normal components. Setting $F=1$ shows $Z_a(1)\le Z_{a'}(1)$. Three successive steps give

$$
 |Z_a(F)/Z_0(1)|^8\le \mu_0(RF).                                 \tag{4}
$$

No uniform division by $Z_a(1)/Z_0(1)$ follows. This is one reason to work with the positive sum.

## Checks on the assumptions

These are site reflections. Neither positivity under link reflections nor an assumed gap is used. Products can involve extended smeared fields if the support condition holds for their entire lattice implementations. A centre-charged line whose representative crosses a seam or an observable not defined on quotient links is outside the assertion. Changing to a nonperiodic grid, to complex topological weights, or to an externally phase-conditioned measure would require a separate proof of (3).
