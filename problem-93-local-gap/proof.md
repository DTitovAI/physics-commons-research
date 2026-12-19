# Quadratic local optimality of a circle of heralded three-ancilla controlled-sign gates

## Result

Use four data ports, three occupied ancillary inputs and the single herald which counts one photon at each of the three indicated outputs. A gate is a complex $7\times7$ contraction with all four logical amplitudes proportional to the controlled sign, with a common scalar $\alpha$, and **all** leakage amplitudes zero, including repeated rows. Write $p=\sqrt6/9$. Multiplying the last detector row by a phase allows $\alpha\ge0$.

**Theorem.** The compact family $\mathcal K$ defined below implements this gate at $p^2=2/27$. There is an $\epsilon>0$ such that every phase-normalized exact gate with Frobenius distance $\delta<\epsilon$ from $\mathcal K$ satisfies
$$
 \alpha\ \le\ p-\tfrac18 p\,\delta^2.
$$
Thus equality at the benchmark value in this neighborhood occurs exactly on the family. The neighborhood allows arbitrary complex changes of all entries of the contraction, including coupling the third ancillary photon and adding vacuum modes in a unitary dilation. The size of the neighborhood is existential. Global optimality remains open.

### Coordinates and the family

Work in the simultaneous input and output order
$(A1,B1,D_1,D_2,A0,B0,S)$.
Here $D_1,D_2,S$ are the occupied ancillary ports. The first four form the core, the next two are idle data rails, the last is the spectator. Set $s=\sqrt2$,
$a=\sqrt{6-2\sqrt6}/6$, $b=\sqrt{6+2\sqrt6}/6$, and
$$
 M=\begin{pmatrix}
 -1/3&s/3&-2/3&-s/3\\
 -s/3&-1/3&s/3&-2/3\\
 sb&sa&a&-b\\
 sa&-sb&-b&-a
 \end{pmatrix},\qquad
 R=\begin{pmatrix}\cos t&i\sin t\\ i\sin t&\cos t\end{pmatrix},\quad
 P=R\oplus I_2.
$$
Take $N_t=(PMP^*)\oplus I_3$. Use real $t$ modulo $2\pi$. This is an internal interferometer change mixing the two active rails. It need not be a local operation on the logical qubits.

Include all row and column phases on the core, with angles $r_j,c_j$ indexed by $j=0,1,2,3$, and independent total phases $d_A,d_B,d_S$ on the three remaining diagonal entries, subject modulo $2\pi$ to
$$
 d_A=r_0+c_0,\qquad d_B=r_1+c_1,\qquad
 d_A+d_B+d_S+\sum_{j=2,3}(r_j+c_j)=0 . \tag{1}
$$
Call the resulting family $\mathcal K$. These phases act by diagonal unitaries on the full matrix, preserving both feasibility and the normalized objective. Each desired input-output pattern acquires phase one, each leakage amplitude is multiplied by a phase. One may allocate the idle and spectator phases to rows.

The core is orthogonal at $t=0$, using $a^2+b^2=1/3$, $b^2-a^2=p$, $2ab=\sqrt3/9$. With the two core ancillas inserted and heralded, its amplitudes on zero and one active photon are $p$ and $pI_2$. In the two-active-photon basis
$$
 v=|11\rangle,\qquad u=(|20\rangle+|02\rangle)/\sqrt2,\qquad
 w=(|20\rangle-|02\rangle)/\sqrt2
$$
the conditioned matrix, with rows for outputs, is
$$
 T=p\begin{pmatrix}-1&0&-2s/3\\0&-1&0\\0&0&1/3\end{pmatrix}.
$$
The inverse input rotation sends $v$ to $xv-iyu$ with $x=\cos(2t)$ and $y=\sin(2t)$. Both $v,u$ have eigenvalue $-p$. This proves the exact identities for the family. At nontrivial angles the data rotation is applied on both sides of the core, with the output rotation undoing the input rotation.

### How to check the algebra

All small matrix calculations below can be verified from a single rule. For active input and output lists $I,O$, take the permanent of $M$ with column list $I,2,3$ and row list $O,2,3$, including repetitions and dividing by the square roots of the occupation factorials for Fock-normalized lists. In a right variation $M(I+\eta E_{ij})$ the derivative is the sum replacing one occurrence of column $j$ by column $i$, with the original normalization. In raw column or row lists the factors of $u,w$ are $1/2,\pm1/2$. The accompanying [exact.py](exact.py) checks the identities, normal matrices, transfer tests and rank minors by rational arithmetic with radicals. No numerical tolerance is used.

## 1. Linearized feasible unitaries

We show that the kernel of the derivative of the full amplitude list on $U(7)$ at fixed $\alpha=p$ is the sum of the family tangents and the spectator mixing directions. All derivatives here are real derivatives with complex amplitude constraints. Undo the phases, and use the unrotated frame by conjugating by $P^*\oplus I_3$. At the point $M\oplus I_3$, write the variation as $(M\oplus I_3)X$, $X^*=-X$. A variation mixing just the spectator with the first six modes has zero first derivative, since a single off-block replacement cannot preserve the spectator count. These are twelve real directions.

**Idle mixing.** Each mixing between the two idle ports vanishes in the kernel by the repeated-idle-output equations on the input with both idles occupied. Consider a column from an idle port into the core, specified by $z\in\mathbb C^4$ in the right variation. On the same input require that every amplitude with one active output and the *other* idle output have derivative zero. The output rotation is invertible on the full active space. The raw matrix in the unrotated frame, divided by $p$, is
$$
 \begin{pmatrix}1&0&-1&-s\\0&1&s&-1\end{pmatrix}.
$$
Consequently $z=K h$, $K=\begin{pmatrix}1&s\\-s&1\\1&0\\0&1\end{pmatrix}$.
Now fill that idle input and the opposite active input. Test the three outputs with both photons active, including the doubles. Removing the output rotation again, the constraints are
$(\lambda L_0+\mu L_1)h=0$, where $(\lambda,\mu)$ is the corresponding column of $R^*$ and
$$
 L_0=\frac13\begin{pmatrix}-8&-4s\\s&-8\\-4&-2s\end{pmatrix},
 \qquad L_1=\frac13\begin{pmatrix}2s&-4\\-8&-s\\4s&-8\end{pmatrix}.
$$
These use raw repeated output rows and are divided by $p$. If $\lambda\mu\ne0$ the first and last rows are independent, since their within-matrix proportionalities are different and the two first rows are independent. Otherwise each matrix already has rank two. Thus $h=0$. Only the indicated idle-to-core entries contribute to these first derivatives by photon counts in each block. Skew-Hermiticity also eliminates the reverse entries.

**Core.** Infinitesimal phases (1) can set the three remaining diagonal phases of the idle and spectator modes to zero, since $d_A,d_B,d_S$ can be freely chosen. This leaves a skew-Hermitian $4\times4$ core variable with 16 real coordinates. Keeping the zero- and one-active-photon amplitudes fixed imposes the corresponding five complex constraints in the unrotated frame, because all single inputs and outputs are tested. Let their order be vacuum, then singles in the order (input,output) $00,01,10,11$. Real skew directions and imaginary symmetric directions separate. Use upper lexicographic pairs, with columns $E_{ij}-E_{ji}$ for $i<j$, or $i(E_{ij}+E_{ji})$ for $i<j$ and $iE_{ii}$ on the diagonal (here the prefix $i$ denotes the imaginary unit). Take the imaginary parts for the latter columns.

The determinants on the first five columns in these two lists are respectively $-32\sqrt3/6561$ and $-8\sqrt6/6561$. On appending the $v$-output row for the $v$ input to the real list, the first six columns give $-128/19683$. On appending the $v$-output row for the $u$ input to the imaginary list, the first six give $64/59049$. Thus the actual double input $xv-iyu$ adds at least one real condition. On real skew variations use the real part when $x\ne0$. If $x=0$ use the real part on imaginary symmetric variations, multiplied by $y$. The output basis can be undone because all active double occupations are tested. The kernel in this core has dimension at most five.

**Counting.** In (1) there are eleven angles and three independent relations, with a one-dimensional redundant phase adding to every core row and subtracting from every core column. The support of the core as a bipartite row-column graph stays connected since its active-to-ancilla and reverse blocks have no zero entries. This gives exactly seven phase tangents. The angle gives an eighth tangent independent of them. Its idle derivatives are zero. With those idle derivatives fixed at zero, phases cannot change the two active diagonal entries to first order, while the angle does if $x\ne0$. If $x=0$ the active off-diagonals vanish and the angle changes them to first order. Thus the eight family tangents already saturate the bound $3+5$. They are supported away from spectator mixing. In particular the family has a smooth local parametrization of rank eight at every parameter value. No uniqueness of the parameters is required.

## 2. A positive normal from logical amplitudes

At each $N_t$ we construct a complex linear combination $F_t$ of allowed amplitudes which is $\alpha$ on every exact gate. This also defines a polynomial on arbitrary matrices. Work with the measured entries at the actual gate in the indicated rail order.

* Let $P_0$ be the idle-idle to idle-idle amplitude. Let $H$ be the two-by-two single-active matrix, columns indexed by the active input. Retain the same occupied idle output as on that input. Use $H'=R^* H R$.
* For the active-active logical input take the vector of the three active output amplitudes and undo the two-photon output rotation. Call this vector $Y$ in the $(v,u,w)$ basis. On an exact gate $Y=-\alpha(xv-iyu)$.

Use the linear functional
$$
 F_t=A P_0+\sum_{j,k=0}^1 W_{jk}H'_{kj}
 +(x\,\ell+i y\,m)Y,\qquad
 A=5x^2/12+y^2/4,
$$
where $h=s/24$ and
$$
 W=\begin{pmatrix}
 1/4+i hxy & h x^2-i xy/6\\
 -h x^2-i xy/6 &1/4-i hxy
 \end{pmatrix},
 \quad\ell=(-1/12,0,-h),\quad m=(0,-1/4,0).
$$
Indeed $A+\mathrm{tr}(W)+x^2/12+y^2/4=1$. This uses just the assigned logical inputs and their allowed output tests, without ever imposing a desired gate on additional inputs.

For a general right variation $E$ in the **unrotated** frame at $M\oplus I_3$, the derivative is $p\,\mathrm{tr}(G E)$. Here $G$ is the ordinary transpose of the following coefficient matrix:
$$
 G^t=
 \begin{pmatrix} L I_2&B\\B^*&I_2\end{pmatrix}
 \oplus (A+1/4)I_2\oplus (1),
 \qquad L=x^2/3+y^2/2,
$$
$$
 B=\begin{pmatrix}m_0&n_0\\-n_0&m_0\end{pmatrix}
     +i xy\begin{pmatrix}s/4&-1/4\\-1/4&-s/4\end{pmatrix},
\quad m_0=-x^2/12,\qquad n_0=-s x^2/3-s y^2/4.
$$
For the core entries apply the column replacement rule to the three coefficients $x^2,y^2,i xy$ of the functional, with $Y=T(xv-iyu)$ in core variations. For idle entries the diagonal of $RWR^*$ is $(1/4,1/4)$, so each idle derivative gets $A+1/4$. The spectator appears once in every term. Off-block first derivatives vanish by the selected input and output counts. This verifies the formula even if the varied matrix need not preserve any blocks.

The normal $G$ is positive definite. Indeed $BB^*=(m_0^2+n_0^2+3x^2y^2/16) I_2$ and, with $\rho=x^2\in[0,1]$,
$$
 L I_2-BB^*=\frac{54-63\rho+24\rho^2}{144} I_2
 \ \succeq\ \frac{15}{144} I_2 .
$$
All these calculations hold after undoing any phases (1) as well.

## 3. A quadratic gap including contractions

Suppose there is a sequence of exact normalized gates violating the claimed inequality, with positive distances $\delta\to0$. Choose a nearest element of the compact family at each step. Undo its phases and rotate coordinates as above, so it is $N=M\oplus I_3$ and the tested matrix is $N(I+E)$ with $\|E\|_F=\delta$. The amplitude polynomial used is the corresponding $F_t$ pulled back to this frame, written $\Phi_t(I+E)$. Contractivity gives
$$
 D=-(E+E^*)-E^*E\succeq0.
$$
Uniformly in the angle, Taylor expansion and the derivative formula give
$$
 \alpha-p=-\tfrac p2\mathrm{tr}\big(G(D+E^*E)\big)
      +\operatorname{Re}\Phi_{t,2}(E)+O(\delta^3),
$$
with $\Phi_{t,2}$ the homogeneous degree-two part. The assumed lower bound on $\alpha-p$ and uniform positivity give $\mathrm{tr}D=O(\delta^2)$ and $\alpha-p=O(\delta^2)$. Along a subsequence the angles converge and $E/\delta$ tends to a unit Frobenius norm skew-Hermitian matrix $X$. Differentiation of all the logical constraints at the limit gives zero amplitude derivative, since every target changes by $O(\delta^2)$. Nearest-point minimality makes $X$ real-Frobenius orthogonal to all eight limiting family tangents. Section 1 forces
$$
 X=\begin{pmatrix}0&z\\-z^*&0\end{pmatrix}
 \quad(6+1\ {\rm blocks}),\qquad \|z\|^2=1/2 .
$$
The quadratic coefficient on this direction is exactly $-p z^* G_6 z$, where $G_6$ is the principal six-mode block. In each permanent the spectator row must then take a nonspectator column $j$, contributing $-\bar z_j$. Its own column replaces that column in the remaining permanent by the linear combination of columns with coefficients $z_i$. Summing is precisely minus the first derivative in the six-mode direction $zz^*$. The argument works with the same multiplicities and normalizations for repeated rows.

Drop the nonpositive defect term, divide by $\delta^2$ and pass to the subsequence. Since $X^* X=(zz^*)\oplus\|z\|^2$, the upper limit is at most
$$
 -\tfrac p2\|z\|^2-\tfrac{3p}{2} z^*G_6 z \le -p/4.
$$
This contradicts a violation of the stated bound with $p/8$. The proof uses limits of feasible sequences, so no parametrization of the whole feasible set by differentiable curves is assumed.

## What the result leaves open

A gate strictly beating the benchmark would have to stay a positive distance from this family after phase normalization. No argument here forces an arbitrary optimizing contraction into that neighborhood. The exact example and the benchmark program test attainment only. The local bound is a written mathematical result, without an asserted global Lean certificate.
