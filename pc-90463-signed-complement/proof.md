# Dimension 109 is impossible for an unrestricted nine-qubit distance-two code

Denis Titov · Independent researcher · PC-90463

**Claim.** Every subspace of nine qubits detecting every single-qubit error has dimension at most 108. This includes impure, asymmetric and nonadditive subspaces. Together with the known construction this gives $100\le K_{\max}\le108$. The optimum is still open.

Background and the starting shifted-complement argument are due to [Xiang, Lemma 1 and Theorem 2](https://doi.org/10.5281/zenodo.25102014), whose unrestricted and pure upper bounds are respectively 109 and 108. We use a signed complement inequality with a cubic correction and an explicit integer separating functional. A starting point for the Gram constraints is Xiang's three-copy approach for pure codes. No numerical optimization assumption or external certificate is required.

## 1. Coordinates and equalities

If a code has dimension at least 109 then any 109-dimensional subspace also has the compression property, with unchanged scalars. Thus fix $K=109$, $N=9$, $D=512$ and assume an orthogonal projector $P$ of rank $K$ with
$$
 x_E=\operatorname{Tr}(PE)/K,\quad P=(K/D)\sum_E x_E E,\quad P s P=x_s P
$$
for each one-site Pauli $s$. Here the $E$ are the Hermitian phase-free Pauli words, including identity. All $x_E$ are real. For two words write $EF=\eta G$ with phase stripped to define $G=E+F$. At each site the labels $(E,F,G)$ are either all zero, have exactly one zero, or are three distinct nonzero letters. Count sites where only $E,F,G$ respectively are zero by $a,b,c$. Count sites of the last kind by $d$, and all-zero sites by $e=9-a-b-c-d$. Define
$$
 z_{abcd}=\sum_{E,F\text{ of this ordered type}}\operatorname{Re}(\eta)x_E x_F x_G.
$$
For odd $d$ it is zero. The real part of $\operatorname{Tr}(EFG)/D$ is invariant under permutation by cyclicity and adjunction. So we store a single value for permutations of $a,b,c$. In sums we count each distinct **ordered** type once, using the same coordinate for its permutations. Out-of-range types have value zero. There are 109 stored coordinates. Put
$$
 i=b+c+d,\quad j=a+c+d,\quad k=a+b+d,\qquad
 u_t=z_{00t0}=\sum_{\mathrm{wt}(E)=t}x_E^2.
$$
These are weights of $E,F,G$ and the usual normalized enumerator. In particular $u_0=1$ and $\sum u_t=D/K$ by Parseval. For the stored vector,
$$
 \sum |z_{abcd}|\le\sum_E |x_E|\sum_F |x_F x_{E+F}|
 \le D(D/K)^{3/2}<6000.                                      \tag{1}
$$
Indeed there are $D^2$ labels, and translation permutes them. Both estimates use Cauchy-Schwarz.

For each fixed $k=0,\ldots,9$, with the sums over the ordered types having this $k$, the rows named idem, same, outside are the left sides minus right sides of
$$
 \begin{aligned}
 K\sum z_{abcd}&=D u_k,\\
 K\sum(k-2d)z_{abcd}&=D z_{1,k-1,0,0},\\
 K\sum(3(9-k)-4c)z_{abcd}&=D z_{1,k,0,0}.
 \end{aligned}                                                \tag{2}
$$
Take the real Pauli coefficient of $G$ in $P^2=P$, multiply by $x_G$ and sum over weight $k$. For the other identities do the same with $P s P s=x_s P s$. Conjugating $F$ by $s$ inserts a commutation sign. For the second row sum over the $k$ choices matching the nonzero letter of $G$ at one site. There are $d$ minus signs. For the third row sum over all $3(9-k)$ choices outside the support of $G$. There are two minus signs at each of the $c$ sites. On the right, $(G+s)s=G$ with phase one in either case. Each ordered triple $(s,G+s,G)$ for the indicated type occurs once, up to permuting the first three counts. At $k=0$ the second right side is zero, at $k=9$ the third is zero.

## 2. Weight rows and control of local bias

Let $p_j(t;n)=[y^j]\bigl((1+3y)^{n-t}(1-y)^t\bigr)$. Write $A^{[0]}=A$, $A^{[1]}=Y^{\otimes n}A^T Y^{\otimes n}$, with global transpose. For Hermitian $A,B$ on $n$ qubits set
$$
 L_{jf}(A,B)=\sum_{\mathrm{wt}(H)=j}\operatorname{Tr}(A H B^{[f]} H)
 =2^{-n}\sum_G(-1)^{f\,\mathrm{wt}(G)}p_j(\mathrm{wt}(G);n)
       \operatorname{Tr}(AG)\operatorname{Tr}(BG).
$$
This follows by counting signs of conjugation at each site. Spin flip changes sign on every nonidentity letter. Thus $L$ is symmetric and nonnegative on pairs of positive operators. The rows KL (equality), u, S, B (nonnegative) are
$$
 K\sum_t(27-4t)u_t-Du_1=0,\quad
 u_j\ge0,\quad \sum_t(-1)^tp_j(t;9)u_t\ge0,\quad
 K^2\sum_t p_j(t;9)u_t-Du_j\ge0.
$$
Use $L_{10}(P,P)=Ku_1$ for KL, and $L_{j1}(P,P)$ for S. The B row is a weakening of $L_{j0}(P,P)\ge K u_j$, by Cauchy-Schwarz on each compressed matrix $PHP$.

For each site $\ell$, set
$$
 r_\ell^2=\sum_{s\text{ at }\ell}x_s^2,\quad
 \sigma^2=\sum_\ell r_\ell^2=u_1,\quad
 T_\ell=2\operatorname{Tr}_\ell P,\quad R_\ell=I_{256}-T_\ell.
$$
Here $0\le r_\ell\le1$ by the one-qubit density matrix of $P/K$. Align its Bloch vector with the local $Z$ axis. Write an isometry onto the code as $|0\rangle A_0+|1\rangle A_1$. Single-site compression gives $A_b^\dagger A_c=\delta_{bc}(1+(-1)^b r_\ell)I_K/2$. Thus the two ranges are orthogonal and the nonzero eigenvalues of $T_\ell$ are among $1\pm r_\ell$. In particular $\overline R_\ell=R_\ell+r_\ell I\succeq0$. The same calculation gives the basis-independent identity
$$
 V_\ell=R_\ell^2-R_\ell=T_\ell^2-T_\ell
 =2\operatorname{Tr}_\ell\left[\left(\sum_{s\text{ at }\ell}x_s s\right)P\right].          \tag{3}
$$
Indeed $T_\ell$ is twice the sum of the two range matrices $A_b A_b^\dagger$, and $V_\ell$ twice their difference times $r_\ell$.

In the rest of the proof use $p_t'=(-1)^{ft}p_j(t;8)$ for each fixed $j=0,\ldots,8$ and $f=0,1$. From $256\sum_\ell L_{jf}(\overline R_\ell,\overline R_\ell)\ge0$,
$$
 p_0'\sum_\ell(38+256r_\ell)^2 +4K^2\sum_{t=1}^8(9-t)p_t'u_t\ge0.              \tag{4}
$$
Every nonidentity word contributes for each omitted site outside its support. For the rows R in the program multiply (4) by 20000 and replace $2\sum r_\ell$ by the upper bound $9/50+50u_1$ from squares. Use $u_0$ for constants throughout.

Here are details of the additional sigma row, specializing Xiang's quadratic argument. Put $x=109/64$, $g(t)=(24-4t)(9-t)$ and
$U=(4/x-2)^2+(8/x)(4/x-2)\sigma/3+16\sigma^2/(9x^2)$.
By $\sum r_\ell\le3\sigma$, (4) at $j=f=1$ implies
$\sum_{t=2}^9(-1)^tg(t)u_t\ge-54U+160\sigma^2$.
For $t=2,\dots,9$ the quantity $166-20t-(-1)^t(14+g(t))$ is nonnegative (even case $4(t-2)(8-t)$, odd case $4(11-t)(9-t)$). Sum against $u_t$. Use $\sum_{t\ge2}u_t=8/x-1-\sigma^2$, $\sum_{t\ge2}tu_t=54/x-(1+2/x)\sigma^2$, and $\sum_{t\ge2}(-1)^tu_t\ge-1+\sigma^2$. This gives
$$
 0\le\frac4{x^2}\big[16x^2-154x+216+72(2-x)\sigma
             -(80x^2-10x-24)\sigma^2\big].
$$
The right side is negative and decreasing from $3/25$ onwards. Hence $\sigma<3/25$, justifying $120^2u_0-1000^2u_1\ge0$ and the local bound $r_\ell\le0.12$.

## 3. A signed complement row

The unshifted $R_\ell$ can have negative eigenvalues. Its spectrum lies in $\{1,r,-r\}$ for $r=r_\ell$. For any two values $s,t$ from this set,
$$
 (st-r^2)(s+t-1)=st+(s^2-s)t+s(t^2-t)+r^2(1-s-t)\ge0.                  \tag{5}
$$
When both are signed $r$, equal signs give zero and opposite signs give $2r^2$. For one value equal to 1 the product is $t(t-r^2)$, which is nonnegative at all three values.

Use eigenbases of $R_\ell$ and $H R_\ell^{[f]} H$, whose spectra agree. Multiply (5) by each squared basis overlap and sum. The overlap matrix has row and column sums one. The two correction terms agree after the sum over $H$ by symmetry of $L$, and $\operatorname{Tr}R_\ell=38$. Thus
$$
 L_{jf}(R_\ell,R_\ell)+2L_{jf}(V_\ell,R_\ell)+p_0'(4K-256) r_\ell^2\ge0.
$$
For a word $G$ on the remaining sites, also denoting its lift by $G$, (3) gives
$$
 \operatorname{Tr}(R_\ell G)=256\,\mathbf1_{G=I}-2K x_G,\qquad
 \operatorname{Tr}(V_\ell G)=2K\sum_{s\text{ at }\ell}x_s x_{G+s}.
$$
Multiply the preceding inequality by 256 and sum over sites. The terms from $x_s x_G x_{G+s}$ have ordered type $(t,1,0,0)$, up to permutation, including $t=0$. In particular these cubic terms occur with negative sign. The resulting rows new are
$$
 p_0'\big[9\cdot38^2u_0+256(8K-256)u_1\big]
 +4K^2\sum_{t=1}^8(9-t)p_t'u_t
 -8K^2\sum_{t=0}^8p_t'z_{1,t,0,0}\ge0.                                  \tag{6}
$$
The $8K$ includes $4K$ from the identity term of $2L(V,R)$, in addition to $4K$ in the spectral inequality. This keeps the local cost quadratic in the biases and retains signed triple information.

## 4. The 24 positive matrices

For a positive operator $A$, the real matrix indexed by Pauli words with entries
$x_E x_F\operatorname{Re}\operatorname{Tr}(A EF)$ is positive semidefinite, by the trace of $A$ times a Hermitian square. Use either all sites ($r=0$) or all except one ($r=1$), lifting the words by identity. Here $r$ is a binary flag, distinct from the local lengths $r_\ell$. For each spin flag $f$ and complement flag $b'$ use respectively
$$
 \begin{array}{c|cc}
  &b'=0&b'=1\\ \hline
 r=0&P^{[f]}& I-P^{[f]}\\
 r=1&2000T_\ell^{[f]}&2000(1.12 I-T_\ell^{[f]})
 \end{array}
$$
All are positive by Section 2. Take the entrywise product with one of three positive kernels indexed by $(h,l)$:
$$
 g_{00}=1,\quad g_{10}=2c-d,\quad
 g_{01}=(c+d)(e-r)-ab .
$$
For $g_{10}$ assign to the three nonzero letters three vectors of squared norm 2 with pairwise inner product $-1$, and zero to identity. Sum their local Gram matrices. For $g_{01}$ use support indicator differences for every unordered pair of retained sites. Their Gram sum is $(9-r)(c+d)-ij$, the displayed expression. The products are Gram matrices by tensoring the vectors.

Compress by summing rows and columns of equal weights. For $r=1$ also sum over the omitted site. Index each matrix by $h+l\le i,j\le9-r-l$. Its entry is the sum over ordered types with weights $i,j$ of $g_{hl}z_{abcd}$ times the factor below. Put $s=(-1)^{fk}$ and $\delta=\mathbf1_{k=0}$. The factors are
$$
 \begin{array}{c|cc}
  &b'=0&b'=1\\ \hline
 r=0&Ks&D\delta-Ks\\
 r=1&e\,4000Ks&e(1120D\delta-4000Ks)
 \end{array}
$$
Indeed the reduction contributes $2Kx_G$ instead of $Kx_G$ and each type permits $e$ omissions. For identity contributions $k=0$ implies $x_G=1$. No orbit multiplicity beyond the stated ordered-type convention is needed.

## 5. Integer separation

The companion file [certificate.json](certificate.json) contains signed integer equality multipliers, nonnegative integer inequality multipliers and integer matrices $H$ keyed by the five digits $hlrfb'$. Take the specified linear combination of rows and add $\langle HH^T,M\rangle$ for each matrix $M$ of Section 4, counting both off-diagonal entries. This is nonnegative on any code. Direct integer accumulation by [check.py](check.py) gives the coefficient of $u_0$ and the largest absolute coefficient among the other 108 coordinates as
$$
 C=-104395963644926045963054802063,\qquad B=6282470714077881096912.
$$
By (1) the combination is at most $C+6000B=-104358268820641578676473330063<0$. This contradiction proves the claim. The nonzero residual coefficients are accounted for in the inequality, with no tolerance. The bound does not imply the existence of a code of dimension 108.
