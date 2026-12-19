# Moving corners, optimal effects and the essential spectrum

## Scope and conventions

This derivation uses the normalization and the two assumptions in [the scientific input](input.md). In particular, the upper construction without a rank cap and finiteness of the corner infimum are inputs. No priority assertion is involved.

Work in \(H=L^2(\mathbb R,dx)\), with the inner product linear in the second slot. We use
\[
 X=x,\qquad Y=-\tfrac i2\partial_x,\qquad
 \widehat h(y)=\pi^{-1/2}\int_{\mathbb R} e^{-2ixy}h(x)\,dx .
\]
In this representation \(Y\) is multiplication by \(y\). Up to irrelevant scalar phases,
\[
 (W_{u+iv}h)(x)=e^{2ivx-iuv}h(x-u).
\]
Fourier conjugation takes \(W_{u+iv}\) to \(W_{v-iu}\). Write \(L=\sqrt{\pi n}\),
\(E_{jl}=W_{(j+il)L}E W_{(j+il)L}^*\), and assume the weak positive sum
\(\sum_{j,l\in\mathbb Z}E_{jl}=I\). Thus every partial sum is a contraction and the normalization gives \(\operatorname{Tr} E=n\). We suppress the dependence of \(E\) and \(E_{jl}\) on \(n\) when convenient.

Use the nonnegative function
\[
 b(z)=\sum_{j\le0}(jL-z)_++\sum_{j\ge1}(z-jL)_+
\]
and write \(D(E)=\operatorname{tr}(b(X)E)+\operatorname{tr}(b(Y)E)\). For \(s,t\in\{+1,-1\}\), put
\[
 d(+1)=0,\quad d(-1)=-1,\quad
 A_{st}^{(n)}=E_{d(s),d(t)},\quad
 w_s^X=(-sX)_+,\quad w_t^Y=(-tY)_+ .
\]
For a four-outcome positive tuple \(F\) summing to \(I\), define
\[
 J(F)=\sum_{s,t}\left(\operatorname{tr}(w_s^XF_{st})+
                  \operatorname{tr}(w_t^Y F_{st})\right),
 \qquad C=\inf_F J(F).
\]
The assumed results are \(C<\infty\) and \(\limsup_{n\to\infty}m_n\le C\), where \(m_n\) denotes the infimum of \(D(E)\) subject to the lattice identity without a rank cap.

### Two trace facts

All costs are sums of positive form traces with monotone spectral truncations. No commutation of an effect with a weight is required. For \(w\ge0\) self-adjoint let \(q=w^{1/2}\). For bounded \(B\ge0\),
\[
 \operatorname{tr}(wB)
 =\sup_{P}\operatorname{Tr}\big(T_q(P)B\big),\qquad
 T_q(P)=\sum_{k=1}^r |qg_k\rangle\langle qg_k|,                 \tag{4}
\]
where \(P\) is the orthogonal projection onto any finite orthonormal family \(g_1,\dots,g_r\) in \(\operatorname{Dom}q\). Here \(T_q(P)\) is a bounded finite-rank operator. Indeed the right side is the supremum of \(\sum_k\|B^{1/2}qg_k\|^2\). If finite, it first bounds the operator \(B^{1/2}q\) on its dense domain and then bounds the squared Hilbert-Schmidt norm of its extension, by using an orthonormal basis in that domain. Its adjoint \(qB^{1/2}\) is then everywhere defined and Hilbert-Schmidt. Conversely, finiteness of the truncated trace limit implies that \(B^{1/2}H\subset\operatorname{Dom}q\) and \(qB^{1/2}\) is Hilbert-Schmidt. This follows by monotone convergence on individual vectors and an orthonormal basis. In either finite case the supremum and the trace equal \(\|qB^{1/2}\|_{\rm HS}^2\), proving (4) also when infinite. For finite trace and \(R=qB^{1/2}\),
\[
 \operatorname{Tr}(T_q(P)B)=\operatorname{Tr}(P RR^*).
\]
Additivity in positive \(B\) follows from truncations. The same argument applied to \(B=SS^*\) gives \(\operatorname{tr}(wSS^*)=\|qS\|_{\rm HS}^2\) when this expression is finite.

If \(0\le B\le I\) and \(T\) is a spectral projection of \(w\) on which \(w\ge a>0\), then
\[
 \|TB\|_{\rm HS}^2,\ \|BT\|_{\rm HS}^2
 \ \le\ \|TB^{1/2}\|_{\rm HS}^2
 \ \le\ a^{-1}\operatorname{tr}(wB).                         \tag{5}
\]
The same estimate holds for any smaller projection. We will also use that \(g(X)k(Y)\) is Hilbert-Schmidt when \(g,k\) are bounded and square integrable. Its squared Hilbert-Schmidt norm is \(\pi^{-1}\|g\|_2^2\|k\|_2^2\) by the kernel from the \(y\) to the \(x\) representation.

## 3. Exhaustion by the four corners and the minimum

Take any sequence \(n\to\infty\) on which \(D(E)\le M<\infty\). The four contractions have a simultaneous weak operator convergent subsequence by a diagonal extraction on a countable dense set. Denote the positive limits by \(F_{st}\).

### Exhaustion

The positive sum \(S_X^{(n)}=\sum_{j\notin\{-1,0\},\,l\in\mathbb Z}E_{jl}\) tends strongly to zero. To see this, take \(f\) bounded and supported on \([-R,R]\), \(R>0\), and expand \(E=\sum_k |h_k\rangle\langle h_k|\) by its positive trace-class decomposition. For fixed \(k,j\), the squared overlaps with \(f\) satisfy
\[
 \sum_l |\langle f,W_{(j+il)L}h_k\rangle|^2
 \le a_L \|f\|_\infty^2\int_{-R}^R |h_k(x-jL)|^2\,dx,
 \qquad
 a_L=\left\lceil\frac{2RL}{\pi}\right\rceil\frac{\pi}{L}.      \tag{6}
\]
Indeed the interval of length \(a_L\) centered at zero contains the support of \(f\). On it the normalized exponentials \(a_L^{-1/2}e^{2ilLx}\) are orthonormal, as \(La_L/\pi\) is an integer. Bessel's inequality gives (6). All the sums of squares are nonnegative.

For \(L>2R\) the shifted intervals \([-R-jL,R-jL]\) are disjoint. For the excluded \(j\) every point there satisfies \(b(x)\ge L-R\), by the terms \((-x)_+\) or \((x-L)_+\). It follows that
\[
 \langle f,S_X^{(n)}f\rangle
 \le a_L\|f\|_\infty^2 M/(L-R)\ \longrightarrow\ 0 .
\]
Here \(a_L\le 2R+\pi/L\). Positivity and the bound by \(I\) imply strong convergence first on these \(f\), then by density on all of \(H\). Applying the same proof in the \(y\) representation to the indices \(l\notin\{-1,0\}\) gives \(S_Y^{(n)}\to0\) strongly. Since
\[
 0\le I-\sum_{s,t} A_{st}^{(n)}
 \le S_X^{(n)}+S_Y^{(n)},
\]
the four effects sum strongly to \(I\) in the limit. In particular \(\sum F_{st}=I\).

### Counting each edge once

Define the edge costs
\[
 B_s^X=\operatorname{tr}(w_s^X E_{d(s),0}),\qquad
 B_t^Y=\operatorname{tr}(w_t^Y E_{0,d(t)}).
\]
The two \(X\) costs are the traces against \(E\) of \((-X)_+\) and \((X-L)_+\), and likewise for \(Y\). Hence
\[
 \sum_s B_s^X+\sum_t B_t^Y\le D(E).                          \tag{7}
\]
Each individual \(A_{st}^{(n)}\) has the indicated two costs \(B_s^X,B_t^Y\). Directly adding all eight costs would count every edge twice.

For fixed \(s\), let \(B=E_{d(s),0}\), \(V=W_{-iL}\), \(q=(w_s^X)^{1/2}\). The pair \(A_{s,+}^{(n)},A_{s,-}^{(n)}\) is \(B,VBV^*\). The modulation \(V\) commutes with \(q\), preserving its domain. For a fixed test projection \(P\) from (4), put \(R=q B^{1/2}\). Then
\[
 \operatorname{Tr}\big(T_q(P)(B+VBV^*)\big)
  =\operatorname{Tr}\big((P+V^*PV)RR^*\big)
  \le (1+\|PVP\|) B_s^X.                                    \tag{8}
\]
Indeed the map \((u,v)\mapsto u+V^*v\) from \(PH\oplus PH\) has squared norm at most \(1+\|PVP\|\) by its cross term, and its product with its adjoint is \(P+V^*PV\). The modulation tends weakly to zero by the Riemann-Lebesgue lemma applied to products of two \(L^2\) functions. Thus \(\|PVP\|\to0\) for fixed finite rank \(P\). For a fixed \(t\) the same bound holds for the two \(Y\) probes, with \(V=W_{-L}\) now a modulation in the \(y\) representation.

Choose one independent finite test projection for each of the four edges. Add (8) and its counterparts and use (7). The sum of the tested traces is bounded by \((1+o(1))D(E)\). Passing to the weak operator limit at fixed probes is legitimate because each \(T_q(P)\) has finite rank. Taking the four independent suprema in (4), applied to the corresponding sums of two limiting effects, proves
\[
 J(F)\le \liminf D(E)                                        \tag{9}
\]
along the chosen subsequence.

### Comparison

For all sufficiently large \(n\), the upper assumption allows choices with \(D(E)\le m_n+1/n\) and with a common finite bound. Taking first a subsequence realizing \(\liminf m_n\) and then weak limits, we obtain
\[
 C\le J(F)\le\liminf m_n\le\limsup m_n\le C .
\]
Consequently \(C\) is attained and \(m_n\to C\). Every weak corner limit along a sequence with \(D(E)\to C\) minimizes \(J\). In the original energy normalization, the unrestricted infimum is
\[
 \frac{\pi n}{6}-\frac12+2\sqrt{\frac{\pi}{n}}\,(C+o(1)).
\]

## 4. Excluding a common rank-one lower bound for adjacent labels

Let \(F\) be any minimizer. Denote an outcome by \(j=(s,t)\). Write \(H_j g=w_s^Xg+w_t^Yg\) for \(g\in C_c^\infty(\mathbb R)\).

Suppose two distinct labels \(a,b\) satisfy \(F_a,F_b\ge |f\rangle\langle f|\) with \(f\ne0\). For an arbitrary unit \(g\in C_c^\infty(\mathbb R)\), put \(P_g=|g\rangle\langle g|\) and
\[
 G_j=(I-P_g)F_j(I-P_g)+P_g/4 .
\]
This is a feasible tuple with finite cost. Indeed for each weight \(w\) in label \(j\), \(q=w^{1/2}\) has both \(F_j^{1/2}H\) and \(g\) in its domain, and
\[
 q(I-P_g)F_j^{1/2}=q F_j^{1/2}-|qg\rangle\langle F_j^{1/2} g|
\]
is Hilbert-Schmidt. The trace facts above and the single vector \(g\) give the assertion.

For \(0<r\le1/4\) put \(\delta=8r^2\) and start from the mixture \((1-\delta)F+\delta G\). At \(a\) add and at \(b\) subtract
\[
 r\big(e^{i\theta}|f\rangle\langle g|+
           e^{-i\theta}|g\rangle\langle f|\big).
\]
The sum remains \(I\). At both labels the mixture dominates
\((1-\delta)|f\rangle\langle f|+\delta P_g/4\). On the two columns \(f,g\), the coefficient matrices with diagonal entries \(1-\delta,\delta/4\) and off-diagonal entries \(\pm r e^{i\theta}\) and their conjugates are positive, since \((1-\delta)\delta/4\ge r^2\). This proves positivity even if the columns are dependent.

For the resulting tuple the cost increment from \(F\) is
\[
 8r^2\big(J(G)-J(F)\big)
 +2r\operatorname{Re}\left(e^{i\theta}
                    \langle (H_a-H_b)g,f\rangle\right).       \tag{10}
\]
To justify (10), truncate the four individual weights at a common finite height \(m\). For each truncated \(w_m\) take the trace of \(w_m^{1/2} A w_m^{1/2}\) for the corresponding effect \(A\). The mixture gives trace-class operators by its finite positive costs, and the variation adds finite-rank terms. In particular, the term from \(|f\rangle\langle g|\) has trace \(\langle w_m g,f\rangle\). For each weight, \(g\) belongs to its full operator domain, since \(g,\widehat g\) are Schwartz functions. Thus the truncated operators on \(g\) converge in \(H\), and the two positive tuple costs converge by monotone truncation. In particular the perturbed cost is finite. This calculation requires no full operator domain assumption on \(f\).

By minimality, (10) is nonnegative for every phase and every such \(r\). Dividing by \(r\) and letting \(r\downarrow0\) gives \(\langle(H_a-H_b)g,f\rangle=0\) for every test \(g\). For adjacent labels the difference on this core is one of \(\pm X,\pm Y\), by \((-x)_+-x_+=-x\). The space \(C_c^\infty\) is a core for \(X\) by cutoff and smooth approximation, and for \(Y\) by density in \(H^1(\mathbb R)\). Hence \(f\) is in the kernel of the corresponding self-adjoint operator, by the definition of the adjoint. Each kernel is zero, as seen in its multiplication representation. This contradiction proves the exclusion.

## 5. Strong convergence for a minimizing limit

Suppose \(D(E)\to C\) and \(A_j^{(n)}\to F_j\) weakly as operators along the subsequence under consideration. Section 3 gives a minimizer and strong convergence of the sums to \(I\). We use the bound \(D(E)\le M\) and the exclusion of Section 4.

Fix \(a=(s,t)\), \(h\in H\), and a coordinate \(Z=X\) or \(Y\). Let \(\sigma\) be its sign in \(a\). The negative tail in this sign satisfies
\[
 \|1_{\{\sigma Z<-R\}} A_a^{(n)}\|\le (M/R)^{1/2}             \tag{11}
\]
by (5) and (7), where the norm here is the operator norm. We prove
\[
 \lim_{R\to\infty}\limsup_n
  \|1_{\{\sigma Z>R\}} A_a^{(n)} h\|=0 .                     \tag{12}
\]
Otherwise choose a further subsequence \(n_k\), \(R_k\to\infty\), and \(\epsilon>0\) for which the norms are at least \(\epsilon\). Put
\[
 T_k=1_{\{\sigma Z>R_k\}},\qquad
 u_k=\frac{T_k A_a^{(n_k)}h}{\|T_k A_a^{(n_k)}h\|}.
\]
These unit vectors tend weakly to zero, as \(T_k\to0\) strongly. After a further extraction the four vectors \(A_j^{(n_k)}u_k\) converge weakly to vectors \(v_j\). We have
\[
 \langle h,A_a^{(n_k)}u_k\rangle=\|T_k A_a^{(n_k)}h\|
 \ge\epsilon,\qquad
 F_j\ge |v_j\rangle\langle v_j|.
\]
The second assertion follows by testing on arbitrary vectors the inequalities
\[
 |A_j^{(n_k)}u_k\rangle\langle A_j^{(n_k)}u_k|
 \le (A_j^{(n_k)})^2\le A_j^{(n_k)} .
\]
For both labels with the opposite sign in \(Z\), (11) and adjointness give \(\|A_j^{(n_k)}u_k\|\le (M/R_k)^{1/2}\). Further, \(\sum_j v_j=0\), because the self-adjoint sums \(\sum_j A_j^{(n_k)}\) converge strongly to \(I\) on every fixed test vector and \(u_k\rightharpoonup0\). Thus the other label with sign \(\sigma\) in \(Z\) has limit \(-v_a\). It is adjacent to \(a\), and both corresponding effects dominate \(|v_a\rangle\langle v_a|\ne0\), contradicting Section 4. This proves (12).

Apply (11) and (12) to both coordinates. For \(P_R=1_{\{|X|\le R\}}\), \(Q_R=1_{\{|Y|\le R\}}\), the product \(P_RQ_R\) is Hilbert-Schmidt by the mixed kernel formula. Given \(f_n=A_a^{(n)}h\), we have \(f_n\rightharpoonup F_a h\) and
\[
 \|(I-P_RQ_R)f_n\|
 \le \|(I-P_R)f_n\|+\|(I-Q_R)f_n\| .
\]
The right side tends to zero in the successive limits \(\lim_{R\to\infty}\limsup_n\). At fixed \(R\) the compact product maps weak convergence to norm convergence, and \(P_RQ_R\to I\) strongly as \(R\to\infty\). It follows that \(A_a^{(n)}h\to F_a h\) in norm for every \(a,h\).

## 6. The essential spectrum for every finite-cost tuple

Here \(F\) can be any four positive effects summing to \(I\) with finite \(J(F)\). Write
\[
 B=F_{++},\qquad G=F_{-+},\qquad K=B+G,\qquad P=1_{(0,\infty)}(Y).
\]
We use \(S\equiv T\) to mean that \(S-T\) is compact. The essential spectrum is the spectrum in the quotient of bounded operators by compact operators.

### Localization and compact commutators

The weights \((-Y)_+\) for \(K\) and \(Y_+\) for \(I-K\) have finite trace. Thus (5) implies
\[
 1_{\{Y<-1\}}K,\qquad 1_{\{Y>1\}}(I-K)
 \quad\text{are Hilbert-Schmidt}.
\]
For any bounded Borel \(g\) of compact support, \(g(X)1_{\{|Y|\le1\}}\) is Hilbert-Schmidt. Splitting into these three spectral regions on the left of \(K-P\) proves that \(g(X)(K-P)\) is Hilbert-Schmidt. The same holds with the factors reversed by taking adjoints. In the position variable, (5) gives that
\[
 1_{\{X<-a\}} B,\qquad 1_{\{X>a\}}G
 \quad\text{are Hilbert-Schmidt for every }a>0 .
\]
We write \(g\) for \(g(X)\) below. Consequently
\[
 \begin{array}{ll}
 gB\equiv0,\quad Bg\equiv0, &\operatorname{supp}g\subset\!\subset(-\infty,0),\\
 gB\equiv gP,\quad Bg\equiv Pg, &\operatorname{supp}g\subset\!\subset(0,\infty)
 \end{array}                                                  \tag{13}
\]
for bounded Borel \(g\). The symbol \(\subset\!\subset\) means compact containment.

We need two facts about \(P\). First, \([g,P]\) is compact for every \(g\in C_0(\mathbb R)\). Second, \(1_A(X)P1_D(X)\) is Hilbert-Schmidt when \(A\) is bounded and the measurable sets \(A,D\) have positive separation. To prove both, regularize the Fourier multiplier of \(P\) to \(e^{-\varepsilon y}1_{\{y>0\}}\), \(\varepsilon>0\). The corresponding bounded operators tend strongly to \(P\) and have kernels
\[
 \frac{1}{\pi}\int_0^\infty e^{-\varepsilon y+2i(x-x')y}\,dy
 =\frac{1}{\pi(\varepsilon-2i(x-x'))}.
\]
For \(g\in C_c^\infty\) the commutator kernel is bounded in absolute value by
\(\left|g(x)-g(x')\right|/(2\pi|x-x'|)\) off the diagonal. Its square is integrable, because
\[
 \int_{\mathbb R}\frac{\|g(\cdot+u)-g\|_2^2}{u^2}\,du<\infty
\]
by the derivative bound at small \(u\) and the triangle inequality at large \(u\). On separated sets we have \(\int_{A\times D}|x-x'|^{-2}\,dx\,dx'\le 2|A|/\operatorname{dist}(A,D)\). Thus dominated convergence gives Hilbert-Schmidt convergence of the regularized kernels in both cases, and strong convergence identifies the operators. Uniform approximation extends compactness of the commutator to \(C_0\).

We next prove
\[
 [g,B]\equiv0\qquad(g\in C_0(\mathbb R)).                     \tag{14}
\]
This requires control at zero as well as (13). By uniform approximation we can take \(g\) continuous of compact support and constant on \([-2a,2a]\) for some \(a>0\). Indeed one can make a continuous cutoff to the constant \(g(0)\) in an arbitrarily small neighborhood of zero. Choose \(R>2a\) with \(g=0\) for \(|x|>R\). Split \(H\) by the position regions
\[
 |x|\le a,\quad a<|x|\le R,\quad |x|>R,
\]
with projections \(S,M,T\), and write \(M_\pm,T_\pm\) for the positive and negative portions. By (13), \(M_+[g,B]\equiv M_+[g,P]\equiv0\) and \(M_-[g,B]\equiv0\). The corresponding right multiplications follow by adjoints with \(\bar g\). The \(S,S\) and \(T,T\) blocks vanish since \(g\) is constant on each such region. For the two remaining off-diagonal blocks observe that
\[
 S B T_-\equiv0,\qquad
 S B T_+\equiv S K T_+\equiv S P T_+\equiv0.
\]
In order, we used \(B T_-\) Hilbert-Schmidt, \(G T_+\) Hilbert-Schmidt, \(S(K-P)\) Hilbert-Schmidt, and the separated-set estimate for \(P\). Taking adjoints controls \(T B S\) as well. This proves (14).

### Consequences of a hypothetical gap

Suppose \(\tau\in(0,1)\) is outside the essential spectrum of \(B\). Choose \(0<\alpha<\tau<\beta<1\) with \([\alpha,\beta]\) in its complement. The spectral projection of \(B\) on this closed interval has finite rank. Indeed a continuous cutoff equal to one there and zero on the essential spectrum yields a compact operator by functional calculus in the quotient, acting as the identity on that subspace. Let
\[
 Q=1_{[\tau,1]}(B)
\]
and let \(p:[0,1]\to[0,1]\) be continuous, zero on \([0,\alpha]\) and one on \([\beta,1]\). Then \(Q\equiv p(B)\), since the difference is supported on that finite-dimensional subspace. By (14) and polynomial approximation,
\[
 [g,Q]\equiv0\qquad(g\in C_0(\mathbb R)).                      \tag{15}
\]
For continuous \(g\) compactly supported in the positive half-line, \(g B^k\equiv g P^k\) for all positive integers \(k\). In the induction step move \(g\) past \(P^k\) modulo compacts and use \(gB\equiv gP\). For negative support, \(g B^k\equiv0\) for \(k\ge1\). Polynomial approximation now gives
\[
 \begin{array}{ll}
 g Q\equiv0,&\operatorname{supp} g\subset\!\subset(-\infty,0),\\
 g Q\equiv gP,&\operatorname{supp} g\subset\!\subset(0,\infty)
 \end{array}                                                  \tag{16}
\]
for continuous \(g\), since \(p(0)=0,\ p(1)=1\).

### Index and its sign

For a projection \(R_0\) and unitary \(U\) with compact commutator, set
\[
 \mathcal B_{R_0}(U)=I+(U-I)R_0=I-R_0+UR_0.
\]
In the quotient by the compacts this is a unitary, since the images of \(U\) and \(R_0\) commute. Atkinson's theorem then gives Fredholmness. With respect to \(R_0H\oplus(I-R_0)H\) it differs by a compact off-diagonal block from the direct sum of \(R_0 U R_0|_{R_0H}\) and the identity. Its index therefore equals that of the compression. We use the convention \(\operatorname{ind} T=\dim\ker T-\dim\ker T^*\), invariance under compact perturbations and constancy on norm-continuous Fredholm paths.

Fix a continuous phase \(\theta\) which equals zero on \((-\infty,-1]\), increases to \(2\pi\) on \([-1,1]\), and equals \(2\pi\) on \([1,\infty)\). For \(-2\le b\le2\), use the unitaries \(U_b\) of multiplication by \(e^{i\theta(x-b)}\). The path is norm continuous by uniform continuity of the phase. Since \(U_b-I\) belongs to \(C_0\) as a multiplier, (15) gives a Fredholm path \(\mathcal B_Q(U_b)\). At \(b=-2\) the support relative to \(I\) is in \([-3,-1]\), so (16) makes the index zero. At \(b=2\) it is in \([1,3]\), whence (16) gives
\[
 \mathcal B_Q(U_2)\equiv\mathcal B_P(U_2).
\]
To compute the latter index, interpolate the bounded real phases \(\theta(x-2)\) and \(\pi+2\arctan x\) linearly. They have identical limits \(0,2\pi\) at the two infinities. Exponentiating gives a norm-continuous unitary path in \(I+C_0(\mathbb R)\). The commutators with \(P\) stay compact, so the index is unchanged. Its endpoint is multiplication by
\[
 u(x)=\exp(i(\pi+2\arctan x))=\frac{x-i}{x+i}
     =1-2\int_0^\infty e^{-v}e^{ivx}\,dv .
\]
The last integral acting on a vector converges in \(L^2\) by the integrable norm bound. Multiplication by \(e^{ivx}\) moves a Fourier vector to \(\widehat h(y-v/2)\). Thus \(u(X)\) preserves \(PH\), so its compression to that space is an isometry. In the Fourier representation \(L^2(0,\infty)\) it equals
\[
 (Th)(y)=h(y)-4\int_0^y e^{-2(y-z)}h(z)\,dz .
\]
The convolution kernel on the full line is integrable, so the integral operator is bounded on the half-line by zero extension. Its adjoint follows by integration on compactly supported test functions and continuity. If \(T^*h=0\), then
\[
 h(y)=4H(y),\qquad H(y)=\int_y^\infty e^{-2(z-y)}h(z)\,dz .
\]
The integral is finite by Cauchy-Schwarz. Writing it as \(e^{2y}\int_y^\infty e^{-2z}h(z)\,dz\) gives a locally absolutely continuous representative with \(H'=2H-h=-2H\) almost everywhere. Hence \(h(y)\) is a constant multiple of \(e^{-2y}\), and direct substitution verifies all such multiples. Therefore \(\dim\ker T=0\), \(\dim\ker T^*=1\), and the index is \(-1\).

This contradicts index zero at the negative end of the translation path. Thus every \(\tau\in(0,1)\) belongs to the essential spectrum of \(B\). It is closed and \(0\le B\le I\), proving
\[
 \boxed{\sigma_{\rm ess}(F_{++})=[0,1].}
\]

### Eigenvalue counts

For every sequence of feasible \(E=E^{(n)}\) with \(D(E)\to C\) and every nonempty open interval \(I_0\subset(0,1)\),
\[
 \operatorname{rank}1_{I_0}(E^{(n)})\longrightarrow\infty .  \tag{17}
\]
This counts eigenvalues with multiplicity, since every \(E^{(n)}\) is positive trace class. First take a simultaneous weakly convergent subsequence of the corner effects. Section 5 gives \(E^{(n)}=A_{++}^{(n)}\to B=F_{++}\) strongly along it. Choose a continuous function \(\varphi\) on \([0,1]\) supported inside \(I_0\) and nonzero at an interior point. Then \(\varphi(B)\) has nonzero image in the quotient by compact operators by the essential spectrum just proved. It has infinite rank. Polynomial approximation on \([0,1]\) gives \(\varphi(E^{(n)})\to\varphi(B)\) strongly. For any \(k\), choose \(k\) vectors whose images under \(\varphi(B)\) are linearly independent. Their Gram determinant stays positive for all sufficiently large \(n\) on this subsequence. Thus the spectral ranks in (17) are eventually at least \(k\). If (17) failed on the original sequence, a subsequence with bounded ranks would have such a further convergent subsequence, a contradiction.

The conclusion even holds for the number of distinct eigenvalues, by choosing arbitrarily many disjoint open subintervals of \(I_0\) and applying (17) to each. All four moving effects are unitarily equivalent to \(E^{(n)}\). The conclusion is independent of the spectral type of the limiting effect.
