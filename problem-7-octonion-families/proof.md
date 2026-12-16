# A real three-parameter family of 24-product algorithms for the octonions

Denis Titov · Independent researcher · OpenPhysics-Bench, Problem 7

**Theorem.** Real octonion multiplication admits decompositions into 24 simple tensors in which three real invariants of marked pairs of input planes range over an open set in $\mathbb R^3$. Even after removing the markings, each equivalence class occurs only finitely often in a suitable local three-parameter chart. Equivalence allows invertible changes of the three variables preserving the tensor, permutations of summands and factor rescalings. Allowing a finite permutation of modes also leaves the finite-fiber assertion intact.

This is a statement about families at a given length. The minimum rank is left open. We make no priority claim for 24, which also appears in [Physics Commons #992](https://github.com/OpenRSI-Foundation/physics-commons/issues/992). The real-existence certificate tests all final inequalities over integers. A separate [commutator identity](split.md) has a rational instance tested by the official checker.

## 1. Eight target slices

Write $\mathrm i$ for the complex scalar and $e_1,e_2,e_3$ for quaternion units with $e_1e_2=e_3$. In the coordinates $1,e_1,e_2,e_3$ write $L_j,R_j$ for left and right multiplication by $e_j$. Write $L(q)=\sum q_jL_j$ and $R(p)=\sum p_jR_j$. Matrices of different handedness commute. Within each triple the matrices are skew and satisfy $A_jA_k+A_kA_j=-2\delta_{jk}I$.

Identify $\mathbb C^4$ with real coordinates (real parts first). Use the two real matrices

$$
\mathcal L(A)=\begin{pmatrix}\Re A&-\Im A\\ \Im A&\Re A\end{pmatrix},\qquad
\mathcal A(C)=\begin{pmatrix}\Re C&\Im C\\ \Im C&-\Re C\end{pmatrix}.
$$

They act by $z\mapsto Az$ and $z\mapsto C\bar z$. Let $T(x,y)$ have components $x^tT_jy$ for the following slices in this order.

$$
\mathcal A(I),\quad \mathcal L(R_1),\mathcal L(R_2),\mathcal L(R_3),\quad
\mathcal L(\mathrm i L_1),\mathcal L(\mathrm i L_2),\mathcal L(\mathrm i L_3),\quad \mathcal A(\mathrm i I).
$$

For the octonions, index the real basis vector by 0, the imaginary units by 1 through 7, use square $-1$ and cyclic triples $(j,j+1,j+3)$ modulo seven on these seven labels. For signed permutations $X,Y,Z$ the identity $T(Xx,Yy)=Z(xy)$ holds. Each list below gives the columns as signed one-based coordinate indices, including the real coordinate.

$$
\begin{aligned}
X&=(1,2,3,6,-4,-8,7,5),\\
Y&=(1,-2,-3,6,4,-8,7,5),\\
Z&=(1,2,3,5,-4,-7,6,8).
\end{aligned}
$$

This identity is checked on all 64 basis pairs in [audit.py](audit.py), function `algebra`. Thus it suffices to span the displayed slices by 24 rank-one matrices. Each contributes one product of linear forms and the expansion coefficients give the outputs.

## 2. Sixteen products for five directions

Take $p,q\in\mathbb R^3$ with lengths below one, all $q_j\ne0$, and $h\in\mathbb R$. Define

$$
P=I+\mathrm i R(p),\qquad D_\pm=P(I\pm\mathrm i L(q)),\qquad c_+=1,\qquad c_-=h+\mathrm i.
$$

The columns $d_0,\ldots,d_7$ are those of $D_+$ followed by those of $D_-$. For a column in group $s$ let $z_r=\sqrt{c_s/\mathrm i}\,d_r$ and let $a_r,b_r$ be the real coordinate vectors of $z_r,\mathrm i z_r$. Take both $a_rb_r^t$ and $b_ra_r^t$. Acting on a complex vector gives

$$
\begin{aligned}
a_rb_r^t+b_ra_r^t &= B_r=\mathcal A(c_s d_rd_r^t),\\
a_rb_r^t-b_ra_r^t &=\mathcal L(-\mathrm i z_r z_r^*).
\end{aligned}
$$

Here $t$ denotes ordinary transpose and $*$ conjugate transpose. Since $D_sD_s^t=(1-|p|^2)(1-|q|^2)I$, summing the first line by groups spans $\mathcal A(I)$ and $\mathcal A(\mathrm i I)$. In particular every one of these sixteen products has a nonzero output coefficient in this construction.

The differences span $\mathcal L(-\mathrm iD_s E D_s^*)$ for any real diagonal $E$, absorbing the common nonzero squared modulus of the scalar multiplier. For $E=I$ the group sum inside the map, including $-\mathrm i$, is $-2\mathrm i(1+|q|^2)P^2$. Also $E_j=L_jR_j$ is real diagonal on the quaternion basis. Subtracting the two groups before multiplying by $-\mathrm i$ gives

$$
D_+ E_j D_+^* -D_- E_j D_-^*
=2\mathrm i P(L(q)E_j+E_jL(q))P=-4\mathrm i q_j P R_j P.
$$

The map $A\mapsto PAP$ preserves the real span of $\mathrm i I,R_1,R_2,R_3$. Indeed $P R_jP=(1-|p|^2)R_j+2p_jR(p)-2\mathrm i p_j I$ and $\mathrm iP^2=\mathrm i(1+|p|^2)I-2R(p)$. The map is invertible since $P(I-\mathrm iR(p))=(1-|p|^2)I$. This gives the three required skew slices.

## 3. Simultaneous diagonalization for the other eight products

For $j=1,2,3$ put

$$
M_j=\mathcal L(\mathrm iL_j)-\sum_{r=0}^7 w_{jr}B_r,\qquad (H,U,V)=(M_1,M_2,M_3).
$$

These are symmetric matrices. Introduce an unrestricted real $8\times8$ matrix $S$ and solve 92 polynomial equations $F=0$,

$$
HS-U=0,\qquad (VS)_{ij}-(VS)_{ji}=0\quad(i<j).
$$

We will have $H$ invertible and $S$ with eight distinct real eigenvalues. Since $HS=S^tH$ and $VS=S^tV$, eigenvectors for distinct eigenvalues are orthogonal for both forms, even when a form is indefinite. For an eigenvector matrix $E$, all three matrices $E^tHE,E^tUE,E^tVE$ are diagonal. Thus the eight outer squares of the rows of $E^{-1}$ suffice. All eight have nonzero coefficient in $H$. Together with Section 2 this yields the claimed 24 products. No eigenvector needs to be rounded in the proof.

## 4. Existence by an integer certificate

Use the 95 coordinates $(p,q,h,w,S)$, with $w,S$ in row order. The center $x_0$ consists of the integers in [center.json](center.json) divided by $Q=10^{60}$. Hold indices 7, 18 and 23 (zero-based) fixed at their center values, respectively $3.858642,3.549155,2.382156$. Use the closed max-norm ball of radius $\rho=10^{-36}$ in the remaining 92 variables. Matrix norms below are maximum absolute row sums.

The following bounds apply also with all 95 coordinates varying. Use the sum of absolute coefficients as polynomial norm, including complex moduli. An entry of $D_s$ has coefficient norm at most 16 by matrix multiplication. An entry of $B_r$ has norm at most $2\cdot16^2=512$ and degree at most five. Thus an entry of $M_j$ has norm at most 4097 and degree at most six. For $F$ use degree seven and coefficient norm $16\cdot4097=65552$. All coordinates have magnitude below 16 on the ball. Summing absolute second derivatives of a degree-$d$ monomial over ordered coordinate pairs costs at most $d(d-1)16^{d-2}$ for $d\ge2$. A Lipschitz constant for the Jacobian is therefore

$$L=42\cdot65552\cdot16^5.$$

In [certify.py](certify.py), `construction` uses the product rule with direction one. The values of $M_j$ or their derivatives have denominator $Q^6$, and $F$ and its Jacobian $J$ have denominator $Q^7$. A rounded numerical inverse only proposes an integer matrix $Y$. For $A=Y/Q$ the code checks, by integer multiplication,

$$
\|AF(x_0)\|_\infty<\rho/4,\quad \|I-AJ(x_0)\|_\infty<1/4,\quad \|A\|_\infty L\rho<1/4.
$$

For example the first two tests compare $4\|Y(Q^7F)\|_\infty/\rho$ and $4\|Q^8 I-Y(Q^7J)\|_\infty$ with $Q^8$. The second inequality implies $A$ invertible. The map $x\mapsto x-AF(x)$ on the 92 coordinates sends the ball into itself and is a contraction of constant below $1/2$. Its unique fixed point in that ball has $F=0$. Denote the full vector by $x_*$. The check gives $\|A\|_\infty<1812$. At the center both squared vector norms are below $1/2$ and $|q_j|>1/100$, so the constraints of Section 2 hold.

An entry of $H$ varies by at most $\delta=6\cdot4097\cdot16^5\rho$ and has magnitude below 16. Expanding the determinant and telescoping each product bounds its variation by $8!\,8\,16^7\delta$. The center determinant exceeds this in absolute value. For $\lambda I-S$ take entry bound 32 and variation $\rho$. The center determinant exceeds $8!\,8\,32^7\rho$ in absolute value at each of the ordered markers

$$ -3,\ -1.5,\ -0.9,\ -0.8,\ 0,\ 1.7,\ 2.6,\ 4,\ 11. $$

Its signs are $+,-,+,-,+,-,+,-,+$. These signs persist at $x_*$, giving eight distinct real roots in disjoint intervals. See [cert-output.txt](cert-output.txt). The audit evaluates the quaternion actions separately, checks all 95 derivative columns by exact interpolation and checks the ten determinants by rational elimination.

## 5. Three intrinsic parameters

Mark the planes spanned by the two first-input factors in each swapped pair. In complex coordinates each plane is the line $\mathbb C d_r$ viewed over $\mathbb R$. The number

$$
g_{ij}=\frac{|d_i^*d_j|^2}{(d_i^*d_i)(d_j^*d_j)}=\frac{N_{ij}}{D_{ij}}
$$

is half the real trace of the product of the two orthogonal projections, as follows by taking realifications of the Hermitian projections. In particular only the two planes matter. Use the three pairs $(2,6),(0,1),(0,3)$, with numbering starting at 0.

A change of input coordinates in a tensor symmetry is necessarily conformal. Indeed if $(Ax)(By)=C(xy)$, taking absolute determinants as maps of $y$ gives $|Ax|^8|\det B|=|\det C||x|^8$ by multiplicativity of the octonion norm. The same holds in the signed coordinates and on the dual space. Thus the three $g$ values are invariant for a fixed marking. Factor rescalings leave the lines unchanged. An unmarked set of 24 terms has finitely many ways to pick the required lines. If exchanges of modes are included, each enlarged orbit is a union of at most six orbits without such exchanges, by projection to the permutation group.

To check independence, release all three fixed coordinates. Augment the 92 full derivative rows with the three rows

$$ W_{ij}=D_{ij}\nabla N_{ij}-N_{ij}\nabla D_{ij}. $$

These are the derivatives of the $g$ values times positive factors $D_{ij}^2$. Each $N,D$ has degree at most eight and coefficient norm at most $(4\cdot16^2)^2=2^{20}$. Only the first six coordinates enter, all of absolute value below one throughout the certificate ball. Therefore the sum of the coefficient norms of the entries in one $W$ row is at most $2\cdot8\cdot(2^{20})^2$ and its degree is at most 15. A Lipschitz bound in row-sum norm for the augmented matrix $K$ is

$$ L'=\max(L,2\cdot8\cdot15\cdot(2^{20})^2). $$

[family.py](family.py) obtains $N,D$ and their derivatives by exact integer computation. On a coordinate line the derivative at zero is the weighted sum of values at integers $-4$ through $4$ with weights $(3,-32,168,-672,0,672,-168,32,-3)/840$, exact on monomials of degrees 0 through 8. The augmented matrix has common denominator $Q^{16}$. The program proposes a rational left inverse $B$ and checks against the original integers that

$$ \|I-BK(x_0)\|_\infty<1/4,\qquad \|B\|_\infty L'\rho<1/4. $$

The norm of $B$ is below 2623. Thus $K(x_*)$ is invertible. See [family-output.txt](family-output.txt). By the inverse function theorem the map $(F,g_{26},g_{01},g_{03})$ gives local coordinates. Restrict to $F=0$ and shrink the neighborhood to keep the strict inequalities, simple eigenvalues and nonzero denominators. This produces a chart with the three $g$ values varying over an open set. The eigenspaces can be ordered by the intervals and bases chosen locally continuously. The preceding finite marking argument proves the finite-fiber assertion even if some markings become equivalent.

This establishes a lower bound of three on the number of local independent parameters. The argument neither classifies all algorithms of length 24 nor supplies a rational point of this real chart.
