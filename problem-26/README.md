# A strict local maximum for the double-dimer packing of regular tetrahedra at every finite period

Denis Titov, 4 December 2026. Physics Commons Problem 26. Partial result submitted for expert review.

**Theorem.** Let $P$ be the four-tetrahedron Chen–Engel–Glotzer packing with density $4000/4671$ specified below. Choose any finite-index subgroup $H$ of its translation lattice. In the space of $H$-periodic configurations with the same labelled bodies per cell, allow each tetrahedron to translate and rotate independently and allow all three period vectors of the supercell to vary. In a neighborhood of $P$, every admissible packing other than a common Euclidean motion of $P$ has strictly lower density. The neighborhood may depend on $H$.

This rules out improving this crystal by a small rearrangement in any prescribed finite supercell. Global optimality, nonperiodic rearrangements and uniform stability as the period grows remain open. The density and coordinates follow from the 2010 construction. The new claim concerns local deformations outside its ansatz. The official checker validates the packing and its L2 density. The argument below and the exact certificates address local optimality. [Chen, Engel and Glotzer](https://arxiv.org/abs/1001.0586) · [Torquato and Jiao](https://arxiv.org/abs/1005.0011) · [Periodic extremality in the terminology of Kallus and Kusner, Definition 2.5](https://arxiv.org/abs/1509.02241)

## Geometry and finite certificate

Use a row matrix $L$ of primitive periods and bodies $T_0,T_1,T_2,T_3$ with centers $c_i$. The file `packing.py` evaluates Eqs. (1), (2), (6) and (13) of Chen–Engel–Glotzer at $(u,v,w)=(3/160,3/64,0)$ and clears denominators. The squared edge in these coordinates is 460800. The witness is `submission/packing.json`. A label $(i,j,m,n)$ means $T_i$ touches $T_j+mL$ and $n$ points from the first to the second. All vectors $m$ are in primitive lattice coordinates.

For each specified pair, `contacts.py` computes all face normals and edge cross products of the two tetrahedra and checks exact projection intervals. Thirty pairs in the indicated finite search box have precisely one oriented supporting normal. These selected pairs suffice. To see why the normal is unique even among directions outside this list, the facets of the difference polytope are supported by a face of one polytope or by nonparallel edges of both. The touching translation therefore lies in the relative interior of one two-dimensional facet of the difference polytope. Each corresponding difference polytope, in the contact position, contains a disk about zero in that plane.

For each pair, `stability.py` computes all vertices $p$ of the common contact set by intersecting the eight closed facet halfspaces, retaining feasible intersections of three independent planes. It finds 76 points counted over the 30 contacts, including ten pairs with noncollinear contact points. Use the signed row

$$n\cdot\{v_j-v_i+mB+\omega_j\times(p-c_j-mL)-\omega_i\times(p-c_i)\}. \tag{1}$$

The variables are center displacements $v$, infinitesimal rotations $\omega$ and period changes $B$ (a row matrix). For a supercell, take $v_i,\omega_i$ at site $r$ and $v_j,\omega_j$ at site $r+m$, with periodic site fields on $G=\mathbb Z^3/H$. The displacement of a center at $r$ is $v_i(r)+rB$. For any chosen basis matrix $S$ of $H$, a deformed supercell with period matrix $L_H'$ has precisely this parametrization with $B=S^{-1}L_H'-L$.

The 76 rational weights in `stress.txt` are strictly positive. A direct sum gives zero force and torque on every particle in a primitive cell and gives $99648\,\mathrm{tr}(L^{-1}B)$ on period changes. Summing the same weights over $G$ gives $99648|G|\,\mathrm{tr}(L^{-1}B)$. The coefficient, all 33 column identities and all signs are checked over the rationals.

For an admissible sequence converging to the reference configuration, divide the displacements by their maximum norm $s$ and take a convergent subsequence. Each limiting row (1) is nonnegative. Indeed, for either occurrence of any common material point $p$, its two displaced positions lie on ordered sides of a separating plane. By compactness and the uniqueness of the original separator, its oriented unit normal tends to $n/|n|$. Taking the difference of those positions gives (1) in the limit. Supercell volume at most the reference volume implies $\mathrm{tr}(L^{-1}B)\leq0$ for these normalized first-order variables. The strictly positive stress then forces equality in every row.

## Elimination of all nonconstant modes

Decompose periodic fields into characters of the finite abelian group $G$. Write $x,y,z$ for the three unit phases of a character. The affine term $mB$ occurs only in the constant mode. Use the vectors

| Symbol | Vector | Symbol | Vector |
|---|---|---|---|
| $n_1$ | $(1,-1,1)$ | $n_4$ | $(-1,1,1)$ |
| $n_2$ | $(1,1,-1)$ | $n_5$ | $(1,-5,1)$ |
| $n_3$ | $(1,1,-5)$ | $n_6$ | $(-5,1,1)$ |

Write $D=(1,1,1)$. At a contact with positive patch area, subtract equalities (1) at three noncollinear points. The difference of the angular velocities of the two bodies is parallel to the contact normal. The following list displays all such pairs. Here $e_i$ are primitive coordinate steps.

| Pair | Shifts and corresponding normals |
|---|---|
| $(0,1)$ and $(2,3)$ | $0$, parallel to $D$ |
| $(0,2)$ | $-e_1+e_2$ and $e_2$ with $n_1$, $0$ with $n_2$, $e_2-e_3$ with $n_4$ |
| $(1,3)$ | $-e_1-e_3$ and $-e_3$ with $n_3$, $-e_1$ with $n_5$, $-e_1+e_2-e_3$ with $n_6$ |

If $x\ne1$, the repeated $n_1$ constraints force $\omega_0,\omega_2$ parallel to $n_1$, and the repeated $n_3$ constraints force $\omega_1,\omega_3$ parallel to $n_3$. The two internal contacts and independence of $n_1,n_3,D$ force all four amplitudes to vanish.

If $x=1$, the zero-phase cycle through the four bodies has successive differences parallel to $D,n_5,D,n_2$. The independence of $n_2,n_5,D$ implies $\omega_0=\omega_2=A$, $\omega_1=\omega_3=C$, and $A-C$ is parallel to $D$. The remaining conditions are $(y-1)A\parallel n_1$, $(y/z-1)A\parallel n_4$, $(z^{-1}-1)C\parallel n_3$ and $(y/z-1)C\parallel n_6$. If $y/z\ne1$ and $y\ne1$, then $A=0$ and hence $C=0$. If $y/z\ne1$ and $y=1$, then $z\ne1$ forces $C=0$ and hence $A=0$. If $y=z\ne1$, use the independence of $n_1,n_3,D$. This exhausts all nonconstant characters for rotations.

With rotations eliminated, equality (1) simply equates the two projected center displacements. The three pairs $(0,2),(0,3),(1,2)$ have the same shift and normal at each of $(-e_1+e_2,n_1),(0,n_2),(e_2-e_3,n_4)$. Subtracting the equations and using independence of $n_1,n_2,n_4$ gives $v_0=v_1=U$ and $v_2=v_3=V$. If $x\ne1$, the two shifts for $n_1$ and for $n_3$ force $U,V$ orthogonal to both normals. Each dimer also has an internal $\pm e_1$ contact with normal parallel to $(1,3,-1)$, giving a third independent constraint. Thus $U=V=0$.

For $x=1,y\ne1$, the internal $\pm e_2$ and $\pm(e_1-e_2)$ contacts force $U,V$ orthogonal to $(-1,1,3)$ and $n_2$, hence parallel to $h=(-2,1,-1)$. The $n_5$ contact with shift $-e_1$ equates the $n_5$ projections of $U,V$. The $n_1$ contact with shift $e_2$ equates the projections of $U,yV$. Since $n_5\cdot h=-8$ and $n_1\cdot h=-4$, $U=V=0$. Finally, if $x=y=1,z\ne1$, three independent normals $n_1,n_2,n_5$ at shifts with third coordinate zero force $U=V$. The three independent normals $n_3,n_4,n_6$ at shifts with third coordinate $-1$ give $U=z^{-1}V$. This proves the elimination for every finite-index subgroup, including oblique supercells. The listed normals, shifts and determinants are verified in `rigidity.py` and `stability.py`.

## The remaining strain and the sign of the second variation

Fix the common Euclidean motion by holding the center and orientation of body 0 at site zero fixed. The preceding argument makes the first-order fields constant on $G$, so $v_0=\omega_0=0$ in the remaining system. The primitive-cell matrix in this gauge has 27 columns. Reduction modulo 101 gives rank 26, which is a lower bound for rational rank because the denominators are invertible modulo 101. The following exact null vector supplies the matching upper bound. All four angular velocities vanish, $v_0=v_1=0$, $v_2=v_3=(1,1/2,3/2)$, and

$$ B_* = \begin{pmatrix}0&0&0\\-1&1/2&-1/2\\0&2/3&4/3\end{pmatrix}, \qquad
\frac{\det(L+tB_*)}{\det L}=1+\frac{t^2}{168156}. \tag{2}$$

A positive quadratic coefficient along a linearized mode alone would be insufficient if other motions could compensate at second order. The following contact estimate controls that possibility.

Suppose a sequence of distinct admissible configurations of nonincreasing volume approached $P$ in the above gauge. Let $s\to0$ be the maximum norm of the center displacements in periodic coordinates, the rotation vectors (local logarithms) and the change $B$ of the periods. For a fixed $G$ this gives a finite-dimensional norm. On a subsequence the normalized variables converge to a nonzero multiple $t$ of the vector in (2). Thus all rotation vectors are $o(s)$ and at each selected pair the first-order normal component of the **actual** center shift difference, including $mB$, is zero to first order.

For that pair put the reference difference polytope in its touching position and orient $\hat n=n/|n|$ outward. It contains a planar disk of fixed radius $r>0$ centered at zero, orthogonal to $\hat n$. Let $d$ be the change in the first center minus the second, so $|d|=O(s)$ and $\hat n\cdot d=o(s)$. Up to Hausdorff error $o(s)$ caused by the rotations, the perturbed difference polytope is the reference polytope translated by $d$. A separating unit normal $v$ satisfies $v\to\hat n$ and its support function on the perturbed difference polytope is nonpositive. Testing the disk yields

$$0\ge r\,|v_{\rm tangent}|+v\cdot d-o(s).$$

Since $v\cdot d=o(s)$, we obtain $v-\hat n=o(s)$. For each original common point $p$, its two material copies move by $O(s)$. Replacing $v$ by $\hat n$ in their exact separation inequality now costs $o(s^2)$. Replacing the actual rotations by their logarithmic first-order terms costs $O(|\omega|^2)=o(s^2)$. Thus each linear row (1) evaluated on the **unnormalized** displacements is at least $-o(s^2)$. There are finitely many rows in the chosen supercell. The hydrostatic stress identity gives $\mathrm{tr}(L^{-1}B)\ge-o(s^2)$.

Expand $\det(L+B)/\det L$ at $B=0$. Its linear term is that trace. Its quadratic term is $s^2t^2/168156+o(s^2)$ by (2), and the cubic term is $O(s^3)$. The volume ratio is therefore greater than one for all sufficiently small members of the sequence. This contradiction proves the theorem.

## Reproduction

Run the following from this folder with Python 3.9 or later. Both certificate verifiers use the standard library. Their saved JSON outputs are included. The official checker is obtained separately from Physics Commons.

```sh
python3 -B packing.py submission
python3 -B rigidity.py
python3 -B stability.py
```

`checks.json` also records a translation-only neighborhood valid uniformly over fixed supercells in the integer coordinates, with every body displaced by less than $183/10$ in sup norm and the periods and orientations fixed. All competing separating axes then continue to overlap strictly, and the normal inequalities are exact. Their weighted sum vanishes, and the translation argument above leaves only a common shift. Seven finite-cell ranks independently test this part of the proof. For the full rotating-body calculation `stability.py` also builds three oblique supercells of indices 3, 5 and 6 and checks their fixed-cell and variable-cell matrix ranks directly. [Official problem](https://openrsi.foundation/openrsi-physics/#task-tetrahedra-packing)
