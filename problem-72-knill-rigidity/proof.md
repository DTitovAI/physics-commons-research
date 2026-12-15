# Equality and rigidity for a two-helper optical controlled sign

Denis Titov · Independent researcher · [OpenPhysics-Bench, Problem 72](https://openrsi.foundation/openrsi-physics/#task-frontier-knill-two-ancilla-cz)

## 1. Convention and exact reduction

Use columns for inputs and rows for outputs. Let $a_0,a_1,b_0,b_1$ be the data rails, also used for the corresponding linear forms. The retained matrix, with two single-photon helper inputs and two selected one-photon detector outputs, is

$$
M=\begin{pmatrix}T&H\\ C&D\end{pmatrix},\qquad M^\dagger M\preceq I.
$$

Additional modes enter and are postselected in vacuum. Products of linear forms represent creation polynomials. For data inputs $a_i,b_j$, multiply their two columns and the two helper columns as linear forms and take the coefficient of the product of the two different detector variables. It must be exactly $g\,s_{ij}a_i b_j$, where $s_{ij}=(-1)^{ij}$ and $g\ne0$. This imposes zero leakage, including bunching. The success probability is $|g|^2$. Write

$$
J=\begin{pmatrix}0&1\\1&0\end{pmatrix},\quad d=\operatorname{per}D,\quad D^\#=J D^tJ,\quad S=dT+H D^\# C .
$$

Here $t$ indicates ordinary transpose. The matrix $S$ describes one data photon with the same helpers and herald. For any input rails $x=a_i,y=b_j$ the full two-photon output polynomial is
$$
 T_x S_y+S_x T_y-d T_xT_y+(C_x^tJ C_y)H_1 H_2 . \tag{1}
$$
Subscripts on matrices denote columns. This follows by separating which two photons go to the detectors. No requirement is imposed on two-photon inputs in a single qubit. In particular, we do not assume the transposed circuit implements a gate.

For a row $w=(\alpha,\beta)$ annihilating $H$, put $wT=(c,e)$. Differentiating (1) once and twice along $w$, using $wS=d\,wT$, yields
$$
 c_i S_{b_j}+e_j S_{a_i}=g s_{ij}(\alpha_i b_j+\beta_j a_i),\qquad
 d c_i e_j=g s_{ij}\alpha_i\beta_j . \tag{2}
$$
This use of missing output directions adapts the method of [our earlier three-helper estimate, §4](https://github.com/OpenRSI-Foundation/physics-commons/issues/990). All steps needed here are given below.

### 1.1. A mixed annihilator

Suppose some $w$ has both parts nonzero. Then $d\ne0$, and the supports of $c,e$ equal those of $\alpha,\beta$, respectively. By rank in (2), one part has singleton support. Exchange qubits if needed and write $\operatorname{supp}\alpha=\{i\}$. For the other index $i'$,
$e_j S_{a_{i'}}=g s_{i'j}\beta_j a_{i'}$. Both $\beta_j$ cannot be nonzero since the two ratios $s_{i'j}/s_{ij}$ differ in sign. Thus both parts have singleton support. Adding a generic scalar multiple of any other annihilator preserves all nonzero coordinates of either row. The annihilator therefore lies in one fixed coordinate pair, and since its dimension is at least two, it equals that coordinate pair.

Relabel these two rails $a_0,b_0$. Sign changes on data columns put the unique minus at $(1,1)$, since the product of the four signs is negative. For each $w=a_0^t,b_0^t$ we have $c_1=e_1=0$ by linearity, since this holds for generic combinations of those rows. We must still rule out an interchange of the two bypasses, as observed in [review #1135](https://github.com/OpenRSI-Foundation/physics-commons/issues/1135). Write the remaining coefficients as $c_0(w),e_0(w)$. At input $(a_1,b_0)$ the first identity of (2) gives
$$
 e_0(b_0^t) S_{a_1}=g a_1,\qquad e_0(a_0^t) S_{a_1}=0 .
$$
Thus $S_{a_1}\ne0$, $e_0(b_0^t)\ne0$ and $e_0(a_0^t)=0$. At $(a_0,b_1)$ the same identity gives
$$
 c_0(a_0^t) S_{b_1}=g b_1,\qquad c_0(b_0^t) S_{b_1}=0 .
$$
Hence $c_0(a_0^t)\ne0$ and $c_0(b_0^t)=0$. The two bypass rows of $T$ are diagonal with entries $u=c_0(a_0^t)$ and $v=e_0(b_0^t)$. Apply the second identity of (2) to $w=a_0^t+b_0^t$ at $(a_0,b_0)$ and the first identity to the individual rows to get
$$
 g=d u v,\qquad S=d\,\operatorname{diag}(u,u,v,v),\qquad |u|,|v|\le1 . \tag{3}
$$
Here and below an overall phase of $g$ may change under our conventions. The two rows of $H$ at $a_1,b_1$ form an invertible matrix $B$. Compress to $a_1,b_1$ and the two helpers / clicks and write this contraction as
$$
 G=\begin{pmatrix} A&B\\ N&D\end{pmatrix},\qquad
 U=\operatorname{diag}(u,v),\quad K=D^\#/d,\quad Q=KN,\quad P=B^{-1}U .
$$
Then the exact active equations are
$$
 A+BQ=U,\qquad QJQ^t-\frac{\operatorname{per}N}{d}J=2PJP^t . \tag{4}
$$
Indeed, after using (3) in (1), the exchange correction must change the sign of $uv\,a_1 b_1$. In the basis $H_1,H_2$ this says that the product of the columns of $Q$ minus $(\operatorname{per}N/d) H_1H_2$ is twice the product of the columns of $P$, giving (4). Conversely, with no couplings from the two bypass inputs into the active block, (3) and (4) suffice. No absence of these couplings was used to get (4).

### 1.2. A pure annihilator has probability strictly below $1/27$

If no mixed annihilator exists, the annihilator is an entire rail pair, say the $a$ pair. Indeed a linear space in the union of two subspaces lies in one of them. Thus $H$ has image exactly the $b$ pair. For $w=a_i^t$ in (2) denote the entries of $wT$ by $c^{(i)},e^{(i)}$. The two right sides for the matching index $i$ are independent, so $c^{(i)}_i\ne0$. The off-diagonal entry $c^{(i)}_{i'}$ must vanish, since otherwise (2) at $i'$ makes both $S_{b_j}$ proportional to a single vector with coefficients proportional to $e^{(i)}_j$, again contradicting independence. Hence
$$
 e^{(i)}_j S_{a_{i'}}=0 .
$$
Both rows $e^{(i)}$ cannot vanish, by the opposite sign ratios in (2). Thus some $S_{a_{i'}}=0$, implying $d=0$ by applying $a_{i'}^t$. If both $S_{a_i}$ vanished the same sign contradiction would result. Relabel and rephase so $S_{a_0}=0$, $S_{a_1}\ne0$ and the minus sign is at $(1,1)$. Then $e^{(0)}=0$. For $u=c^{(0)}_0$ and $s=g/u$ we have
$$
 S_{b_j}=s b_j .
$$
In particular $S=H D^\# C$ has rank two, $D$ and $N_b=(C_{b_0},C_{b_1})$ are invertible, and $C_{a_0}=0$.

The two equations for $a_1$ give $e^{(1)}_j S_{a_1}=(g s_{1j}-c^{(1)}_1 s)b_j$. Exactly one right side vanishes. For the other index $j_*$ we obtain
$$
 |c^{(1)}_1|=|u|,\quad S_{a_1}=\kappa S_{b_{j_*}},\quad
 C_{a_1}=\kappa C_{b_{j_*}},\quad |\kappa e^{(1)}_{j_*}|=2|u|.
$$

Put $k=|\kappa|>0$. The $a_1$ row norm gives $|u|^2\le k^2/(4+k^2)$. Write $H_b$ for the nonzero square block of $H$. The column and row Gram inequalities give
$$
 |\det H_b|^2\le\det(I-D^\dagger D),\qquad
 (1+k^2)|\det N_b|^2\le\det(I-DD^\dagger),
$$
using the extra proportional column in the second inequality. Taking determinants in $sI=H_b D^\# N_b$, with $\lambda_1,\lambda_2$ the singular values of $D$, gives
$$
 |g|^2\le\frac{k^2}{(4+k^2)\sqrt{1+k^2}}\prod_{r=1}^2\lambda_r(1-\lambda_r^2)<\frac1{27}. \tag{5}
$$
Indeed $4+k^2\ge4k$ and each factor is at most $2/(3\sqrt3)$. Thus every candidate at or above $2/27$ is covered by (4), with no division by a possibly vanishing helper permanent in the discarded case.

## 2. Classification with a unitary retained matrix

**Theorem.** Suppose $M$ itself is unitary. Then every nonzero exact gate in this model has probability $2/27$. Up to rail labels, phases as above, independent helper and detector permutations and phases, paired data rephasings, and qubit exchange, the following list is exhaustive. The bypass entries are one. Set
$$
 x=\tfrac13,\qquad d=\sqrt{2/27},\qquad
 a=\sqrt{(x+d)/2},\quad b=\sqrt{(x-d)/2},\quad
 D=\begin{pmatrix}a&b\\-b&a\end{pmatrix},\quad K=D/d,\quad W=K-D^\dagger/(1-x).
$$
Take $R=\sqrt3 D$, and for any real $\theta$ let
$$
 N=\sqrt{1-x}\,R\,(\cos(\theta/2)I+i\sin(\theta/2)J),\qquad
 B=(W N)^{-1},\qquad A=I-BKN. \tag{6}
$$
The list need not have distinct representatives at all parameter values. The modulus $|\operatorname{per}N|=(2/3)\sqrt{2/3}\,|\cos\theta|$ nevertheless distinguishes a continuum under the stated equivalences. It is the modulus of the transition amplitude from the two active inputs alone to the two clicks. At $\theta=0$ one recovers a real Knill representative up to signs. Indeed, in the four-mode order with data first, multiplying the matrix in Knill's Eq. (11) on the left by $\operatorname{diag}(1,-1,-1,1)$ and on the right by $\operatorname{diag}(1,-1,1,-1)$ gives this representative. In particular the theorem is about **all** exact six-mode gates, with no optimality or reality hypothesis.

**Reduction.** In the pure case of §1.2, equation (1) at $a_0,b_j$ gives $T_{a_0}=u a_0$, and $C_{a_0}=0$. Unitarity would give $|u|=1$, inconsistent with the strictly nonzero $e^{(1)}_{j_*}$ in a row with diagonal modulus $|u|$. Thus §1.1 applies. Its bypass rows have unit norm, so $|u|=|v|=1$. Their columns have no other entries. Rephase the two output pairs, obtaining $U=I$ and a unitary $G$. In particular,
$$
 B^\dagger B=I-D^\dagger D>0,\qquad NN^\dagger=I-DD^\dagger>0.
$$
Since $[I,\ BK]G=[I,\ B(I+KD)]$, equality of row Grams gives
$$
 KK^\dagger=(I+KD)(I+KD)^\dagger .
$$
If $K$ were singular a nonzero left null row would contradict this equality. Multiplying the row Gram identity by the inverses of $K$ and $K^\dagger$ gives
$$
 D+K^{-1}\ \text{is unitary}. \tag{7}
$$
The vanishing off-diagonal row Gram $A N^\dagger+B D^\dagger=0$ gives
$$
 P=W N,\qquad W=K-D^\dagger(I-DD^\dagger)^{-1}.
$$
Writing $E=NJN^t$, which is invertible, we now have the homogeneous **linear** test on symmetric matrices
$$
 {\cal L}(E)=K E K^t-2W E W^t-E_{12}J/d=0 . \tag{8}
$$
All indices of two-by-two matrices here are one-based. We classify (7) and impose (8). Exact determinant identities used below are checked in the accompanying arithmetic verification.

### 2.1. The possibilities in (7)

For $D=\left(\begin{smallmatrix}a&b\\c&e\end{smallmatrix}\right)$ set $m=ae$, $n=bc$, $\Delta=m-n$. Then
$$
 D+K^{-1}=\frac2\Delta
 \begin{pmatrix}ma&-nb\\-nc&me\end{pmatrix}.
$$
Permuting or rephasing rows and columns of $D$ just permutes or rephases the clicks and helpers. The exact gate and (7)–(8) are preserved with the corresponding changes of the other blocks.

* With a zero entry we may take $D=\left(\begin{smallmatrix}1/2&r\\0&1/2\end{smallmatrix}\right)$, $0\le r<3/4$, by (7) and strict contractivity of $D$.
* Otherwise $|a|=|e|$, $|b|=|c|$ by the diagonal and off-diagonal moduli of a unitary of order two. Orthogonality of its two rows imposes $3\arg(m/n)=\pi$ modulo $2\pi$, meaning $(m/n)^3$ is negative real. Indeed for a unitary with nonzero entries the product of the diagonal entries divided by the product of the off-diagonal entries is negative real. The ratio for (7) is $(m/n)^3$.
* For $m/n<0$ we can take $D=\left(\begin{smallmatrix}a&b\\-b&a\end{smallmatrix}\right)$ with $a>b>0$, after a possible permutation since $d\ne0$. Put $x=a^2+b^2<1$ and $d=a^2-b^2$. The norm condition $4(a^6+b^6)=x^2$ gives $3d^2=x(1-x)$, so $x>1/4$.
* For the other two arguments we can take $D=\left(\begin{smallmatrix}a&b\\b&a\end{smallmatrix}\right)$, $a>0$, $b=at z$, $z>0$, $t=\exp(\pm i\pi/6)$. Here $4(a^6+|b|^6)=a^4+|b|^4-a^2|b|^2$, giving $a^2=1/(4(1+z^2))$.

### 2.2. Exclusion of the triangular and complex branches

In the triangular case, the matrix of (8) in the coordinates $(E_{11},E_{12},E_{22})$ has determinant
$$
 \frac{512(256r^4+1)}{(16r^2-9)^3}.
$$
This identity follows by substitution using
$$
 K=\begin{pmatrix}2&4r\\0&2\end{pmatrix},\qquad
 W=\frac1{16r^2-9}
 \begin{pmatrix}4(8r^2-3)&32r(2r^2-1)\\16r&4(8r^2-3)\end{pmatrix}.
$$
Thus there is no nonzero $E$.

In the complex branch the real Hadamard basis diagonalizes $D,K,W,J$ simultaneously. Write
$$
 c_\pm=a(1\pm t z),\quad k_\pm=c_\pm/d,\quad
 w_\pm=k_\pm-\overline{c_\pm}/(1-|c_\pm|^2),\quad l_\pm=k_\pm^2-2w_\pm^2.
$$
In that basis the old entry $E_{12}$ equals half the difference of the two new diagonal entries. The off-diagonal multiplier and the determinant on diagonal entries are respectively
$$
 q=k_+ k_--2w_+ w_-,\qquad h=l_+l_--(l_++l_-)/(2d).
$$
For clarity put $y=z^2$, $\omega=t^2$, $L=3y^2+5y+3$. Substitution, using $\omega^2=\omega-1$, gives
$$
 q=\frac{4(1+y) f}{3 L (y^2+2y-(2y+1)\omega)},\qquad
 h=\frac{64(1+y)^2 j}{9 L^2 (y^4+4y^3-4y-1+(1-6y^2-4y^3)\omega)},
$$
where
$$
\begin{aligned}
 f&=\omega(y-1)(y^2-y+1)-y^3+9y^2+7y,\\
 j&=2\omega(y^6+18y^5+18y^4-18y^2-18y-1)\\
  &\quad -17y^5+44y^4+97y^3+80y^2+19y+2 .
\end{aligned}
$$
The two last denominator factors are $-\omega(1+\omega y)^2$ and $\omega^2(1+\omega y)^4$ respectively, so neither can vanish. A zero of either multiplier would require its corresponding numerator to vanish. The imaginary part forces $y=1$, since $y^6-1$, $y^5-y$ and $y^4-y^2$ have the same strict sign off one for $y>0$. But $f(1)=15$ and $j(1)=225$. Thus (8) again has trivial kernel.

### 2.3. The real rotation branch

Put $Z=\operatorname{diag}(1,-1)$. On the line spanned by $I$, (8) multiplies by
$$
 x/d^2-2/(1-x)^2=(1-3x)/(1-x)^2 ,
$$
since $WW^t=(1-x)^{-2}I$. On coordinates $(Z,J)$ its matrix is
$$
 \begin{pmatrix}p&q\\-q&p-1/d\end{pmatrix},\quad
 p=\frac{13x-3}{3d(1-x)},\quad q=\frac{2ab(5x-3)}{x(1-x)^2}.
$$
For example, the first column has coordinates $(p,-q)$ by expanding $(a+ib)^2/d^2-2((a+ib)/d-(a-ib)/(1-x))^2=p+iq$. The determinant is
$$
 -\frac{(3x-1)(12x^2-17x+3)}{x(1-x)^4}.
$$
The second polynomial is strictly negative on $[1/4,1]$ by convexity and its endpoint values. Consequently $x=1/3$ is forced. Now $p=\sqrt6$, $q=-\sqrt3$, and the kernel is
$$
 \operatorname{span}_{\mathbb C}\{I,F\},\qquad
 F=RJR^t=\sqrt{2/3}\,J+Z/\sqrt3 .
$$
This **two-dimensional** kernel matters. Removing its scalar direction would lose genuine complex solutions.

### 2.4. Recovery of the matrices and converse

Here $N/\sqrt{1-x}$ is unitary. So $E/(1-x)$ is unitary and has the form $m I+n F$. As $F$ is a real symmetric involution with trace zero, $|m|^2+|n|^2=1$ and $\operatorname{Re}(m\bar n)=0$. Up to a common phase this is $i\sin\theta\,I+\cos\theta\,F$. The matrix $N$ in (6) realizes it. Any other factor differs on the right by a unitary $Y$ preserving $J$ by $YJY^t=J$, after matching the common phase. Each row of $Y$ then has product of its entries zero, so $Y$ is diagonal or anti-diagonal with phase entries. These choices are implemented by simultaneous exchange of the qubits and/or phases on active inputs with inverse phases on their corresponding outputs. This also implements the common phase. The formulas for $B,A$ now follow from $P=B^{-1}=WN$ and (4).

Conversely (6) gives $B^\dagger B=(1-x)I$, $A=-B D^\dagger N/(1-x)$ and $N N^\dagger=(1-x)I$. The two row blocks of $G$ are orthonormal and mutually orthogonal. Equations (8) and (4) hold, and using identity bypasses gives all forty coefficients in the original gate equations. This proves the theorem.


## 3. Local parameter count, with conventions specified

[Uskov et al., discussion following Fig. 2](https://arxiv.org/pdf/0808.1926) report a numerical dimension of eleven near Knill's solution. Here is a precise count for **unscaled complex matrices satisfying the exact amplitude equations**, before imposing the contraction inequality or taking quotients. Near any member of (6) this set is a smooth manifold of complex dimension eleven. The count for its unitary subset is eight **real** dimensions before phase identifications.

Indeed $d,\det D$ and all four entries of $D$ remain nonzero. The annihilator argument still applies without the norm condition. In §1.2 the pure case already forces $d=0$ before any norm bound. The bypass labels are locally fixed, since the rank-two helper image varies continuously and only finitely many coordinate pairs are possible.

The click columns of the bypass inputs must vanish locally. For example take the input $a_0,b_1$, and put $c=C_{a_0}$, $n=C_{b_1}\ne0$. Equations (1) and (3) and independence of $H_1,H_2$ give, in their basis, the polynomial identity
$$
 ((Kc)_1 z_1+(Kc)_2 z_2)((Kn)_1 z_1+(Kn)_2 z_2)
       =(c^t J n/d)z_1z_2 .
$$
If $c\ne0$, invertibility implies the two factors occupy opposite axes. Canceling their nonzero coefficients gives $\operatorname{per}(K^{-1})=d$. But $\operatorname{per}(K^{-1})=d^3/(\det D)^2$ and $d^2-(\det D)^2=4D_{11}D_{12}D_{21}D_{22}\ne0$. The other bypass works the same way. Equation (3) now fixes their full columns.

There are eight free complex entries of $N,D$ and two nonzero complex bypass transmissions. For given $N,D$, (4) fixes $PJP^t$ with a nonsingular right side. This leaves one complex dimension of $P$, since the derivative onto symmetric matrices is surjective via $\delta P=\tfrac12 Z' P^{-t}J$ for symmetric $Z'$. Then $B=UP^{-1}$, $A=U-BKN$, and all original equations hold. This gives $8+2+1=11$. Dividing by common nonzero complex scale would reduce this dimension by one.

For the unitary subset the four entries of $D$ have fixed moduli and fixed cross-ratio phase, leaving three independent phases. Fixing these by a smooth local rephasing, $E/(1-x)$ has two independent phase eigenvalues in the fixed $F$ basis. Factoring $E$ adds one continuous phase by the stabilizer calculation in §2.4. The two unit bypass transmissions give the remaining two parameters. These choices are independent local coordinates since $D,E,N,U$ are read back from the matrix in that gauge. Discrete relabelings require no additional dimension.

