# A sharp result for arbitrary mixing in the five-dimensional complement

**Theorem.** Let $S=A\otimes B$, where $A,B$ are two-dimensional local subspaces of two qutrits. Let $P=q+L$, where $q$ is any rank-one projector on $S$ and $L$ is any rank-three projector on $S^\perp$. Then $I+tP$ is separable for $0\le t\le t_*=(1+\sqrt{17})/4$. This bound is sharp for the class. In particular it excludes **every** rank-four projector attaining the maximal value $\eta_2(P)=1/2$ from giving an entangled state at the APPT endpoint. The white-noise threshold for the class is $9/(10+\sqrt{17})=0.6372536068\ldots$. The decomposition below allows arbitrary complex coherences between the missing product corner and the rest of $S^\perp$.

## Reduction to two local compressions

Let $a,b$ be the missing local unit vectors, and split $S^\perp$ as $(A\otimes b)\oplus(a\otimes\mathbb C^3)$. In the generic case there are an orthonormal basis $u_1,u_2$ of $A$, an orthonormal basis $\beta_1,\beta_2,\beta_3$ on Bob, and numbers $0<h_i<1$, $j_i=1-h_i$ such that $L$ projects onto the three orthonormal vectors
$$
\sqrt{h_i}|u_i,b\rangle+\sqrt{j_i}|a,\beta_i\rangle \quad(i=1,2),
\qquad |a,\beta_3\rangle .
$$
To verify this, diagonalize the compression of $L$ to $A\otimes b$. For an eigenvector $r_i=|u_i,b\rangle$ of the compression, the vector $Lr_i-h_i r_i$ lies in the second summand and has norm $\sqrt{h_i(1-h_i)}$. Those normalized vectors are orthogonal, as follows from $L^2=L$. The first two displayed vectors are $Lr_i/\sqrt{h_i}$. The third unit vector in the range perpendicular to them lies entirely in the second summand. Projections with a compression eigenvalue equal to zero or one are limits of this form. For instance, in an orthonormal range frame, overlap with the two-plane and with its complement has maximal possible rank on a dense open set, by the minor conditions. The separable cone is closed.

It suffices to handle $t=t_*$. Put $k=t/2$, $z_i=|\langle b|\beta_i\rangle|^2$ and $z_3=1-z_1-z_2$. The Bob matrix on Alice's extra row $a$ is
$$
W=I+t\big(j_1|\beta_1\rangle\langle\beta_1|+
           j_2|\beta_2\rangle\langle\beta_2|+|\beta_3\rangle\langle\beta_3|\big),\qquad
c=\langle b|W^{-1}|b\rangle=\frac{z_3}{1+t}+\sum_{i=1}^2\frac{z_i}{1+t j_i}.
$$
For $w_i=h_i j_i(1-z_i)>0$, choose
$$
x_i=\frac{(1-k^2)\sqrt{w_i}}{\sqrt{w_i}+k\sqrt{w_{3-i}}}.
$$
These satisfy $0<x_i<1$ and $(1-x_1)(1-x_2)=k^2$. Work first with $z_i$ and $w_i$ away from zero. Limits cover the remaining cases by continuity of the input states.

Keep on $S$ the operator $D\otimes I_B+tq$, with $D=\sum_i(1-x_i)|u_i\rangle\langle u_i|$. It is separable for any $q=|\psi\rangle\langle\psi|$. Indeed filtering by $D^{-1/2}$ on Alice reduces it to the identity plus a pure term. If $V$ is the two-by-two coefficient matrix of $\psi$ in orthonormal bases, the magnitude of the negative partial-transpose eigenvalue of the filtered pure term is $t|\det V|/\sqrt{\det D}$. The product of the two Schmidt coefficients of a unit vector is at most $1/2$, so this quantity is at most one. Apply the two-qubit PPT criterion and undo the invertible local filter. [Horodecki, Horodecki and Horodecki](https://arxiv.org/abs/quant-ph/9605038)

For each $i$ give the two-row space $\operatorname{span}(u_i,a)\otimes\mathbb C^3$ the following operator in its Alice block form.
$$
\begin{pmatrix}
T_i & t\sqrt{h_i j_i}\,|b\rangle\langle\beta_i|\\
t\sqrt{h_i j_i}\,|\beta_i\rangle\langle b| & f_i W
\end{pmatrix},
\qquad T_i=(1+t h_i)|b\rangle\langle b|+x_i I_B .
$$
The top-left terms and retained $S$ operator give precisely the original two rows. Each off-diagonal block reconstructs its part of $tL$. Any leftover positive fraction of $W$ on $a$ is separable.

By a rank-one Schur complement, positivity before partial transpose requires
$$
 f_i\ge e_i=\frac{t^2h_i j_i}{(1+t h_i)(1+t j_i)}.
$$
Positivity after transposing Alice requires
$$
 f_i\ge d_i=t^2 h_i j_i c
 \left(\frac{z_i}{1+t h_i}+\frac{1-z_i}{x_i}\right).
$$
In fact $d_i\ge e_i$. Set $v=1-z_i$. The ratio $d_i/e_i$ is at least
$$
\left(1-v\,\frac{t h_i}{1+t}\right)
\left(1+v\left(\frac{1+t h_i}{x_i}-1\right)\right).
$$
Here the first factor bounds $c(1+t j_i)$ below using $W\preceq(1+t)I$ on the other two eigenvectors. The product is concave in $v$, has value one at zero and at least one at unity, since $(1+t j_i)(1+t h_i)\ge1+t$ and $x_i\le1$. Thus set $f_i=d_i$. Both two-row operators are PPT on $2\otimes3$ and therefore separable provided $d_1+d_2\le1$.

## A closed-box polynomial inequality

Using the chosen $x_i$, the remaining requirement is exactly
$$
t^2 c\left[\sum_i \frac{h_i j_i z_i}{1+t h_i}
 +\frac{w_1+w_2+2k\sqrt{w_1w_2}}{1-k^2}\right]\le1. \tag{1}
$$
We give a finite proof over the entire parameter domain using nonnegative Bernstein polynomials. Set $A_i=1+t h_i$, $B_i=1+t j_i$, $A=A_1A_2$, $D=(1+t)B_1B_2$ and $C=z_3B_1B_2+(1+t)(z_1B_2+z_2B_1)$, so $c=C/D$. Define $E=h_1j_1z_1 A_2+h_2j_2z_2 A_1$ and
$$
G=(1-k^2)(DA-t^2CE)-t^2CA(w_1+w_2),\qquad
F=G^2-(2kt^2CA)^2w_1w_2.
$$
All cleared denominators are positive. Thus $G\ge0$ and $F\ge0$ imply (1).

The following certificate is reproducible with exact integers in $\mathbb Z[\omega]$, where $\omega=(1+\sqrt{17})/2$, $\omega^2=\omega+4$ and $t=\omega/2$. Use variables $s_i=2h_i-1\in[-1,1]$, $u=z_1+z_2\in[0,1]$ and $\beta\in[0,1]$ with $z_1=u\beta$, $z_2=u(1-\beta)$. The polynomials used in the integer replay are $2^{19}G$ and $2^{38}F$. Split the two signs of each $s_i$ and choose a largest coordinate among $|s_1|,|s_2|,u$. Denote it by $r$ and write the other two as $r v,r w$. Each of these 12 charts is a closed four-cube in $r,v,w,\beta$. In every chart the second polynomial is divisible by $r^2$.

On each chart all tensor-product Bernstein coefficients of $2^{19}G$ and $2^{38}F/r^2$ are strictly positive. The executable certificate generates every coefficient. In one variable of degree $n$, the coefficient at index $j$ is $\sum_{i=0}^j a_i\binom ji/\binom ni$ for input power coefficients $a_i$. The replay applies this identity along the four coordinates and multiplies each axis by $n!$ to retain integers. Signs of $x+y\omega$ are tested by integer comparisons using $(\sqrt{17})^2=17$. Hence $G>0$ and $F\ge0$ on the cubes, including $r=0$. Positivity of coefficients proves the bound between all parameter values as well as at the endpoints. [Exact coefficient replay](face_scalar.py) · [Independent polynomial and matrix checks](verify.py)

This leaves $1-d_1-d_2\ge0$ of the row $W$ and proves the theorem. Mixing with the identity gives every smaller $t$. Sharpness follows from $P=P_{\mathrm{antisym}}+|22\rangle\langle22|$, which develops a negative partial transpose for every $t>t_*$. The [sharpness examples](sharp.md) give the determinant, the exact stronger result when a maximally distillable core omits the missing corner, and explicit members outside every local sign basis.
