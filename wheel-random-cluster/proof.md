# Strict edge anticorrelation on wheels and whirls

Let a wheel have a hub and $n\ge3$ rim vertices. Its spokes are $s_i$ and its rim edges are $r_i=(i,i+1)$, with cyclic indices. For a set $A$ of edges put $\nu(A)=|A|-(n+1)+k(A)$, where $k(A)$ counts all connected components, including isolated vertices. Give $A$ weight $q^{\nu(A)}\prod_{e\in A}v_e$, with arbitrary $v_e>0$ and $0\le q<1$. Use $0^0=1$. Allow one modification: for the single configuration consisting of the entire rim and no spokes, replace its coefficient $q$ by $\rho\ge0$.

**Theorem.** At each fixed $n\ge3$ and $0\le q<1$, every pair of distinct occupied edges has strictly negative covariance for every positive assignment of activities if and only if
$$
q\le\rho\le1.
$$
At $\rho=q$ this is the wheel random-cluster measure: for $q>0$ take physical FK edge activities $qv_e$, since the weights then differ by the constant $q^{n+1}$. At $\rho=1$ this is the nullity polynomial of the rank-$n$ whirl. Relaxing the rim circuit-hyperplane changes the rank only of that single edge set. Thus all wheel and whirl matroids of rank at least three are $Z$-Rayleigh for $0<q\le1$. At $q=1$, $\rho=1$, edges are independent. The two forest-limit endpoint statements at $q=0$ are already known. The sharp interval for $0<q<1$ and the all-rank random-cluster result are the claims of this note.

## Two transfer matrices

Put $a_i=v_{s_i}$, $b_i=1/v_{r_i}$, $d=1-q$, $C=2-\rho$. Multiplying the partition function by $\prod_i b_i$ makes $b_i$ the activity of a **missing** rim edge. The resulting multiaffine polynomial is
$$
P=\operatorname{tr}\prod_{i=1}^n U(a_i)D(b_i)-C,\qquad
U(a)=\begin{pmatrix}1+qa&a\\0&1\end{pmatrix},\quad
D(b)=\begin{pmatrix}1+b&0\\db&1\end{pmatrix}.
$$
To see this, set $u=(1,d)^t$, $e=(1,0)^t$, so $D(b)=I+bue^t$. Fix a nonempty set of missing rim edges. Each intervening rim path $I$ contributes $1+\sum_{\emptyset\ne S\subset I}q^{|S|-1}\prod_{i\in S}a_i$. Indeed, the first spoke attaches the path to the hub and each additional spoke creates one independent cycle. The factors multiply over paths. This is precisely $e^t(\prod_{i\in I}U(a_i))u$, including at $q=0$ by polynomial continuity. With no missing rim edge, the trace minus $C$ equals $\prod_i(1+qa_i)-1+\rho$, the required coefficient polynomial.

For marked variables $x,y$ write $\mathcal R=P_xP_y-PP_{xy}$. The covariance of their two indicator variables is $-xy\mathcal R/P^2$. Replacing a missing-rim indicator by its complement reverses a mixed covariance and preserves a rim–rim covariance. We need $\mathcal R>0$ for equal types and $\mathcal R<0$ for mixed types. Multiaffinity lets us set the two marked variables to zero when evaluating $\mathcal R$.

## Two missing rim edges

Write $L,R$ for the cyclic products of the unmarked factors between the two marks. In the basis with columns $u,(0,1)^t$, a marked derivative is $\operatorname{diag}(1,0)$. Write the matrices of $L,R$ in this basis as $\left(\begin{smallmatrix}A&B\\E&F\end{smallmatrix}\right)$ and $\left(\begin{smallmatrix}A'&B'\\E'&F'\end{smallmatrix}\right)$, with determinants $m,n'>0$. Expanding the two marked factors gives
$$
\mathcal R=C A A'-m n'-m B'E'-n' B E.
$$
In each word $B\ge0$ and $E\le0$: in original coordinates the factors are nonnegative and preserve $0\le y\le d x$. Moreover $A=e^tLu>\det L=m$. Each factor divided by its determinant preserves or increases the first coordinate of a positive vector. Every interval between distinct rim marks contains a spoke factor, which strictly increases it on a vector with positive second coordinate. The same gives $A'>n'$. Therefore $\mathcal R>0$ for $C\ge1$.

## Two spokes

For $0<q<1$ transpose the word, reverse its order, and conjugate by $T=\operatorname{diag}(1,dq)$. The identities $T U(a)^t T^{-1}=D(qa)$ and $T D(b)^t T^{-1}=U(b/q)$ exchange the roles of the marks while preserving the trace and multiplying the two derivatives by positive constants. The preceding proof applies.

At $q=0$ a marked spoke derivative is $E_{12}$. Multiplying the matrices in the original basis gives
$$
\mathcal R=(\det R)L_{21}^2+(\det L)R_{21}^2+C L_{21}R_{21}.
$$
Each intervening word contains a positive rim factor and has positive lower-left entry. This proves strictness for $C\ge1$.

## One spoke and one missing rim edge

Starting just past the spoke, let $L$ be the word before the marked rim, and let $R$ be the word from just past that rim to the marked spoke. Thus $L$ consists of $p$ consecutive pairs $DU$ and $R$ of $n-1-p$ pairs $UD$. Either word may be empty. Use
$$
v=(q,1),\quad \ell=vLu,\quad r=e^tRe,\quad
\alpha=\frac{\det L}{\ell},\quad\beta=\frac{\det R}{r},\quad
J_R=(d,-1)R(1,-q)^t .
$$
The two derivative matrices are $ev$ and $ue^t$, so $P_{ab}=\ell r>0$. Direct expansion gives
$$
\frac{\mathcal R}{\ell r}=C-\alpha J_R-\beta L_{22}+q\alpha\beta. \tag{1}
$$
For example, one can verify (1) as a polynomial identity by clearing $\ell r$ and inserting $P_a=vLR e$, $P_b=e^tRLu$, and $P=\operatorname{tr}(LR)-C$.

Here is the word comparison needed to control all four quantities. Use the swap matrix $S=\left(\begin{smallmatrix}0&1\\1&0\end{smallmatrix}\right)$ and
$$
H=\begin{pmatrix}q&1\\1&-1/d\end{pmatrix},\qquad Hu=e .
$$
For a single factor $X$ set $B_X=SXS$, $A_X=HXH^{-1}$ and $t_X=\det X$. Explicitly,
$$
\begin{aligned}
B_U&=\begin{pmatrix}1&0\\a&1+qa\end{pmatrix},&
A_U&=\begin{pmatrix}1+qa&0\\a&1\end{pmatrix},\\
B_D&=\begin{pmatrix}1&db\\0&1+b\end{pmatrix},&
A_D&=\begin{pmatrix}1+b&db\\0&1\end{pmatrix}.
\end{aligned}
$$
Both matrices have nonnegative entries, $A_X/t_X\le B_X$ and $B_X/t_X\le A_X$ entrywise. Multiplication preserves these comparisons for whole words in their original order. The $(1,1)$ entry of $A_L/\det L$ is $\ell/\det L$. Each normalized $A_X$ has first diagonal entry 1, hence $1\le1/\alpha\le L_{22}$. Similarly $1\le1/\beta\le J_R$ follows from the $(2,2)$ entry of $B_R/\det R$ and of $A_R$. In particular $0<\alpha,\beta\le1$.

At least one upper bound is strict. If $L$ contains a pair $DU$, the $(1,1)$ product contains the positive off-diagonal term $dba$ in $B_D B_U$, compared with $dba/((1+b)(1+qa))$ in the normalized $A_D A_U$. If $R$ contains a pair $UD$, the same terms occur in entry $(2,2)$ of $A_U A_D$ and the normalized $B_U B_D$. The diagonal entries of every other factor are positive, so strictness propagates. One of those pairs exists since $n-1>0$.

Consequently $\alpha J_R+\beta L_{22}>\alpha/\beta+\beta/\alpha\ge2$. Equation (1) gives $\mathcal R/(\ell r)< C-2+q=q-\rho$. This proves the required strict sign for $\rho\ge q$.

## Sharpness

Set all unmarked $a_i,b_i$ to zero in the normalized polynomial, while leaving the marked activities positive. This is a convenient boundary evaluation of a polynomial. For two rim marks $\mathcal R=C-1=1-\rho$, and for a mixed pair $\mathcal R=C-2+q=q-\rho$. If $\rho>1$ the first sign is reversed. If $0\le\rho<q$ the second sign is reversed. In either case continuity supplies strictly positive finite activities realizing a positive covariance for occupied edges. The number of rim vertices plays no role in this argument.
