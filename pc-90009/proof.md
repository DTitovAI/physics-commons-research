# A two-mode counterexample for every gap and stability margin

**Physics Commons PC-90009.** The proposed equality is false for every allowed pair. In fact
$$
\inf_{d\ge1} a_d(q,s) \ \le\ a_2(q,s)\ \le\ \operatorname{artanh}q\ <\ a_1(q,s).
$$
This settles the yes/no question. The middle bound is an upper bound on an infimum. Sharpness of that bound is left open.

We use the model and scalar comparison in [Kangqiao Liu's proposal, issue 298](https://github.com/OpenRSI-Foundation/physics-commons/issues/298). Set $J=1$ and use its real-space convention. The construction uses a large but finite onsite term. The problem bounds the two hopping norms and imposes no such cap on the onsite matrix.

## 1. Construction

Fix $0<q<1$, $0<s<1-q$. Choose $0<\gamma<s$, define
$$
 a=\frac{1+q+\gamma}{2},\quad b=\frac{1-q-\gamma}{2},\quad
 h(z)=az+bz^{-1}-i\gamma .
$$
Choose $0<c<\gamma/s$ and write $d_0=\sqrt{1-c^2}$. Let $M\ge1$ be large enough that
$$
 cM>s+c,\quad R=\frac{M}{cM-s-c},\qquad \frac{R^2+cR}{M}<\gamma-cs .
$$
Such a finite $M$ exists since $R\to1/c$. Fix it independently of the chain length. Take
$$
 U=\begin{pmatrix}c&-d_0\\ d_0&c\end{pmatrix},\qquad
 H(z)=U\begin{pmatrix}h(z)&0\\0&-iM\end{pmatrix}.
$$
Explicitly $T_+=U\operatorname{diag}(a,0)$, $T_-=U\operatorname{diag}(b,0)$ and $T_0=-iU\operatorname{diag}(\gamma,M)$. Left multiplication by $U$ is part of the specified dynamics. It changes eigenvalues while preserving singular values. All physical input and output vectors stay in the original orthonormal basis.

The hopping norms sum to $a+b=1$. The scalar ellipse is
$h(e^{ik})=\cos k+i[(q+\gamma)\sin k-\gamma]$.
It encircles zero once counterclockwise. The squared modulus is a concave quadratic in $\sin k$ because $q+\gamma<1$. Its endpoint values are $q^2$ and $(q+2\gamma)^2$. Thus the two singular values are $|h|,M$ with minimum over the circle equal to $q$. The determinant $-iM h$ has winding one.

## 2. Every open chain is stable

Write $F_L$ for the scalar tridiagonal matrix with superdiagonal $a$, subdiagonal $b$, diagonal $-i\gamma$. In mode-major order the new chain is
$$
 H_L=(U\otimes I_L)\operatorname{diag}(F_L,-iM I_L).
$$
Conjugating $F_L$ by the diagonal with entries $(b/a)^{(j-1)/2}$ makes both off-diagonals $\sqrt{ab}$. The sine basis then gives the scalar eigenvalues $E_j-i\gamma$, where $E_j=2\sqrt{ab}\cos(\pi j/(L+1))$. Use the same invertible transformation on both modes, only to compute the spectrum. It commutes with $U\otimes I_L$. The eigenvalues $w$ of $iH_L$ therefore come from
$$
 U\operatorname{diag}(p,M),\qquad p=\gamma+i E_j,\qquad |p|^2\le\gamma^2+4ab=1-q^2-2q\gamma<1 .
$$
In particular
$$
 w^2-c(M+p)w+Mp=0,\qquad w(cM-w)=p(M-cw).
$$
If $\operatorname{Re}w\le s$, the latter equation gives
$|w|(cM-s)\le M+c|w|$, hence $|w|\le R$. But the former gives
$$
 \gamma-cs\le |p-cw|=\frac{|w^2-cpw|}{M}
 \le\frac{R^2+cR}{M}<\gamma-cs .
$$
This contradiction shows $\operatorname{Im}\lambda(H_L)<-s$ for all $L$. No large-$L$ limit of eigenvalues or numerical spectral test is needed.

## 3. Exact response in the physical basis

Invert the original factorization. For distinct cells $j,k$ the response block is
$$
 P_j H_L^{-1}P_k^\dagger=\operatorname{diag}((F_L^{-1})_{jk},0)U^\dagger .
$$
Thus the two edge norms are exactly the absolute scalar entries even though the scalar chain with damping $\gamma$ on its own would miss the stability requirement. The tridiagonal cofactor formula gives $G_L=a^{L-1}/|\det F_L|$ since $a>b$. With $D_L=\det F_L$,
$$
 D_0=1,\quad D_1=-i\gamma,\quad D_L=-i\gamma D_{L-1}-abD_{L-2}.
$$
The characteristic roots are $-iar$ and $iat$ with
$$
 r=\frac{\gamma+\sqrt{\gamma^2+4ab}}{2a},\quad
 t=\frac{-\gamma+\sqrt{\gamma^2+4ab}}{2a},\quad 0<t<r<1.
$$
Indeed $r$ is the positive zero of
$P_\gamma(x)=(1+q+\gamma)x^2-2\gamma x-(1-q-\gamma)$, with opposite signs at 0 and 1. The solution is
$D_L=[(-iar)^{L+1}-(iat)^{L+1}]/[-ia(r+t)]$.
The larger root dominates for each fixed $\gamma>0$, so the exponent is the limit
$$
 \alpha(H)=-\log r=\log\frac{1+q+\gamma}{\gamma+\sqrt{1-q^2-2q\gamma}} .
$$
For $\delta_2>\delta_1$, $P_{\delta_2}(x)-P_{\delta_1}(x)=(\delta_2-\delta_1)(1-x)^2$. The positive zero in $(0,1)$ strictly decreases. The exponent therefore strictly increases with $\gamma$, giving $\alpha(H)<a_1(q,s)$ by the scalar formula in the question. Taking the infimum over fixed arrays as $\gamma\downarrow0$ gives the stated upper bound $\frac12\log((1+q)/(1-q))$. The limit takes place after the length limit. No single array with $\gamma=0$ is used.

## 4. A fully rational instance

Choose $q=1/2$, $s=1/4$, $\gamma=1/5$, $c=3/5$, $d_0=4/5$, $M=128$. Then $a=17/20$, $b=3/20$, $R=2560/1519<2$ and $(4+2c)/M=13/320<1/20=\gamma-cs$. The strict comparison follows already from
$$
 P_\gamma(11/20)=-23/4000<0<7/1600=P_s(11/20).
$$
Numerically the two-mode exponent is $0.590781894552$ versus the single-mode minimum $0.603456102602$. The limiting upper bound for this pair is $0.549306144334$. None of the strict inequalities relies on rounded decimals.

## 5. Check of the scalar benchmark

For completeness, here is a short restatement of the key comparison from [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/298). For scalar hoppings $A,B$, onsite $C$, write $a'=|A|,b'=|B|$. Winding one forces $A\ne0$ and both roots of $Az^2+Cz+B$ inside the unit disk, including a possible zero. Order their moduli $r'\ge t'$, so $a'r't'=b'$. Stability excludes $r'=0$. The determinant recurrence bounds its magnitude by $(L+1)(a'r')^L$, so the exponent is at least $-\log r'$. Testing the symbol on the radial projection of the larger root gives
$q\le a'(1-r')(1+t')=a'-b'-a'(r'-t')$.

All points on the segment $C+2\sqrt{AB}[-1,1]$ have imaginary part at most $-s$ by the finite-chain spectra and continuity. Write the two roots times $A$ as $a'r'e^{i(\phi+\theta)}$ and $a't'e^{i(\phi-\theta)}$. For $t'>0$, choose the sign of the square root to match $e^{i\phi}$. The segment point at parameter $\cos\theta$, rotated by $e^{-i\phi}$, has components $-a'(\sqrt{r'}-\sqrt{t'})^2\cos\theta$ and $-a'(r'-t')\sin\theta$. Its modulus is at most $a'(r'-t')$. For $t'=0$ use $|C|=a'r'$. Hence $a'-b'\ge q+s$. Putting $u=-\log r'$ gives
$$
 q\le(a'+b')\sinh u-(a'-b')(\cosh u-1)
 \le\sinh u-(q+s)(\cosh u-1).
$$
The last expression increases strictly, and equality yields the stated scalar bound. The scalar $h$ of section 1 with $\gamma=s$ realizes it by the same ellipse and determinant computation. This verification uses the proposer's benchmark and makes no claim of novelty for the scalar case.
