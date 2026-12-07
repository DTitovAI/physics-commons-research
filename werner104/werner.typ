#set document(title:"A one-sided locality criterion for qubit Werner correlations", author:"Denis Titov",keywords:("Bell nonlocality","Werner state","trine POVM","spherical moments"))
#let ink=rgb("#172b40")
#let green=rgb("#00665c")
#let grey=rgb("#516a7a")
#let sans="Arial"
#let mini(body)=text(font:sans,size:8.9pt,fill:grey,body)
#set page(paper:"a4", margin:(top:23mm,bottom:22mm,left:24mm,right:24mm),
header:context [#mini[DENIS TITOV #h(1fr) QUANTUM INFORMATION #h(6pt) / #h(6pt) 7 DECEMBER 2026] #v(-4pt) #line(length:100%,stroke:.5pt+rgb("#bbc9cf"))],
footer:context [#line(length:100%,stroke:.5pt+rgb("#bbc9cf")) #v(-1pt) #mini[FRONTIER 104 #h(5pt) / #h(5pt) SUBMISSION FOR REVIEW #h(1fr) #counter(page).display("1") #h(3pt) / #h(3pt) #counter(page).final().at(0)]])
#set text(font:"Libertinus Serif",size:12.1pt,fill:ink,lang:"en")
#set par(justify:true,leading:.60em,spacing:.97em)
#set heading(numbering:"1.")
#show heading.where(level:1): it => block(above:11pt,below:9pt)[#text(font:sans,weight:"bold",size:16pt,fill:green)[#counter(heading).display() #h(4pt)#it.body]]
#show heading.where(level:2): it => block(above:11pt,below:6pt)[#text(size:13.0pt,weight:"bold",fill:ink)[#it.body]]
#show link: set text(fill:green)
#show math.equation.where(block:true): set block(above:.75em,below:.75em)
#let note(body)=block(width:100%,inset:(left:11pt,right:11pt,top:8pt,bottom:8pt),stroke:(left:1.7pt+green),fill:rgb("#eff7f5"),body)
#let sub(body)=text(font:sans,size:10pt,fill:grey,body)
#let ref(n,body)=block(inset:(left:0pt),above:.55em,below:.55em)[#set par(hanging-indent:21pt,justify:false)
#text(size:10.5pt)[#box(width:21pt)[#text(fill:green)[#n]]#body]]
#let E = $bb(E)$
#let s2 = $S^2$
#let foot(body) = text(size:10.3pt,fill:grey,body)
#let labeltxt(body) = text(font:sans,weight:"bold",size:9.3pt,fill:green,tracking:0.6pt,body)
#labeltxt[RESEARCH NOTE  /  RESTRICTED LOCALITY THEOREM]
#v(4pt)
#block[#set par(justify:false)
#text(size:24pt,weight:"bold")[A one-sided locality criterion for qubit Werner correlations]]
#v(4pt)
#sub[Denis Titov #h(6pt) · #h(6pt) Independent researcher #h(6pt) · #h(6pt) AI-assisted research note]
#v(7pt)

A Bell test on a noisy singlet can use measurements with three or four outcomes. Which such choices can be ruled out before searching for a Bell inequality? We give a common local model for a continuum of measurement choices on one side, with arbitrary finite qubit measurements on the other.

#note[*Main consequence.* At visibility $13749/20000 = 0.68745$, every finite family made of rotated trines and regular tetrahedral measurements on one side is Bell local against all measurements on the other. One may mix the two types and rotate every setting independently. A party may also randomize and relabel outcomes locally.]

= Statement and scope
Consider $rho(v) = v Pi_- + (1-v) I_4/4$ for $0 <= v <= 1$, with $Pi_-$ the projector onto the two-qubit singlet. For each setting of a positive operator-valued measure (POVM), write the nonzero effects as $w_i (I + n_i dot sigma)$ with Pauli vector $sigma$, $w_i > 0$, $sum_i w_i = 1$, $sum_i w_i n_i = 0$ and $norm(n_i) <= 1$. Write the other party's effects similarly with $p_j, u_j$. The desired probabilities are
$ P(i,j) = w_i p_j (1 - v n_i dot u_j). $

*Theorem.* For each setting of the first party define
$ M = sum_i w_i n_i n_i^top, quad
  m_star = lambda_"max"(M) + (max_i norm(n_i)^2 - "tr" M)/3. $
Let $m>0$ bound $m_star$ from above for all these settings. There is a local hidden-variable model whenever $v sqrt(m) <= 49/100$. The roles of the parties can be exchanged. The result applies to finite menus with any finite number of outcomes.

For rank-one effects $"tr" M=1$ and only the largest eigenvalue matters. A uniform trine has $M$ equal to half the projector onto its plane, while a regular tetrahedron gives $M=I_3/3$. The certified local ranges therefore extend through $0.49 sqrt(2) approx 0.692965$ for trines and $0.49 sqrt(3) approx 0.848705$ for tetrahedra alone.

#foot[*Implication for the search.* A violation at the target requires at least one setting on each side with $m_star > (9800/13749)^2 approx 0.508054$. This condition is necessary only. Sharp binary measurements have $m_star = 1$ and lie outside this exclusion at the target. The unrestricted problem remains open in this work.]

For settings that fail this simple test, Section 5 gives an exact criterion within a broader family of models. Sections 6 and 7 apply it to three-outcome settings, and Section 8 bounds the best possible value of the auxiliary moment constant.
#pagebreak()
= Constructing the local model

Take a single shared direction $ell$ uniform on the unit sphere. All expectations below use its normalized area measure. Set $r=49/100$, $k=1/sqrt(m)$ and $h=1/(2m)$. For a setting of the first party put $t_i=n_i dot ell$ and take response probabilities
$ f_i = w_i [ 1+k t_i + h (t_i^2-ell^top M ell - (norm(n_i)^2-"tr" M)/3) ]. $
The centered first moment and the definition of $M$ give $sum_i f_i = 1$. The definition of $m_star$ gives $f_i >= w_i(1 + t_i/sqrt(m))^2/2 >= 0$. The quadratic term in parentheses has zero average on the sphere.

#note[*Moment lemma.* For every centered list $(p_j,u_j)$ as on page 1, there is a measurable probability partition $g_j >= 0$, $sum_j g_j = 1$, with
$ E g_j=p_j, quad E[ell g_j]=r p_j u_j, quad E[ell ell^top g_j]=p_j I_3/3. $]

Apply the lemma with $-u_j$ and mix the result with the constant partition $p_j$ in proportions $v/(k r)$ and $1-v/(k r)$. The second moments cancel all quadratic terms in $E[f_i g_j]$, and the first moments give exactly $P(i,j)$ on page 1. Each setting uses its own response function of the same $ell$. This proves the theorem given the lemma. In particular, the response assigned to one party is independent of the other party’s choice of setting.

== Reducing the lemma to a support inequality
Write $ell=(x,y,z)$ and $Phi=(x^2-z^2,y^2-z^2,x y,y z,z x)^top$. Consider all vectors of masses and first moments of partitions satisfying $E[g_j Phi]=0$ for each label. This set is compact and convex. Indeed, the constraints are weak-∗ closed in a finite product of unit balls of $L^infinity$, which are weak-∗ compact, and the moment map is continuous there. The trace identity on the sphere supplies the full second moment.

For arbitrary real scores $alpha_j$ and vectors $beta_j$, the score at our target is bounded by
$ sum_j p_j (alpha_j+r beta_j dot u_j) <= H :=
  min_(t in RR^3) max_j (alpha_j + r norm(beta_j-t)). $
This follows by centering. The minimum exists by coercivity. By finite-dimensional separation, it suffices to attain at least $H$ with some allowed partition for each score. Its masses need not equal the target masses.

If an active index has $beta_j=t$, use only that label. Otherwise optimality implies that zero lies in the convex hull of the unit vectors $N_j=(beta_j-t)/norm(beta_j-t)$ for active indices, by the subgradient rule for a finite maximum. Take a minimal such subset, of size two to four by Carathéodory's theorem. It suffices to find a partition on these labels with
$ E[g_j Phi]=0, quad N_j dot E[ell g_j] >= r E g_j. $
// score sum on next page
#pagebreak()
= Covering all active directions

Indeed, summing the last inequalities after multiplication by $norm(beta_j-t)$ gives score at least $H$, since $E ell=0$ and the used indices are active. This completes the separation argument once the following construction is verified.

== The farthest pair
Choose the farthest pair with angular distance $2a$. The minimum pairwise inner product is at most $-1/3$. To see this, square $sum_j q_j N_j=0$ for positive weights of sum one and use $sum_j q_j^2 >= 1/4$. Hence $a>54 degree$. If $a >= 79 degree$, label hemispheres by the sign of $(N_1-N_2) dot ell$. Their quadratic moments are isotropic by antipodal symmetry, and their conditional mean vectors are $plus.minus (N_1-N_2)/(2 norm(N_1-N_2))$. Both projections are $sin(a)/2 > 0.49$. This includes the two-label case.

For the rest, choose orthogonal coordinates and write $s_a=sin a$, $c_a=cos a$, and similarly for other angles. The four directions take the form
$ N_(1,2)=(plus.minus s_a,0,c_a), quad N_3=(s_b,c_b s_f,-c_b c_f), quad N_4=(s_d,-c_d s_g,-c_d c_g). $

Minimality in the four-label case forces the two remaining $y$ coordinates to have opposite strict signs. Otherwise centering forces both to vanish, leaving a planar set where three labels suffice. Reflect and reorder to obtain $0<f<=g<180 degree$. Swapping the first pair fixes $b>=0$. To cancel $y$, the last weights must be proportional to $c_d s_g$ and $c_b s_f$. Their combined $z$ coordinate is proportional to $-c_b c_d sin(f+g)$ and must be negative, so $f+g<180 degree$. For three labels take $f=g=0$ and $d=b$, duplicating the third direction and merging its two responses at the end.

== Necessary inequalities
The root box in degrees for $(a,b,f,d,g)$ is
$ [54,79] times [0,90] times [0,90] times [-90,90] times [0,180]. $
Put $D_a=-cos(2a)$. Comparing the other pairwise distances to $2a$ gives
$ s_a s_b+c_a c_b c_f <= D_a, quad s_a abs(s_d)+c_a c_d c_g <= D_a, $
$ s_b s_d + c_b c_d cos(f+g) >= -D_a. $
The weighted sum of the last two vectors must lie in the cone generated by the negatives of the first pair. Comparing its $x$ and $z$ components yields
$ c_a abs(s_b c_d s_g+s_d c_b s_f) <= s_a c_b c_d sin(f+g). $
These weak inequalities also hold for the duplicated label. All orthogonal changes of frame preserve the sphere law, isotropic second moments and the scalar products used here. A box is discarded only when ordering, the sum restriction or a necessary inequality fails throughout. All other leaves carry explicit response tables.
#pagebreak()
= A finite certificate for the continuum

Each retained box has a partition of the sphere that works throughout it. The file `sharp.json.gz` stores a binary tree. Each internal node bisects one of the five coordinates at its exact midpoint. A negative leaf requires a fresh geometric exclusion. Every other leaf indexes a table.

== From cell probabilities to exact responses
For a table with parameter $n$, tile the sphere by polar and azimuthal intervals of step $pi/n$. The $2n^2$ cells are in polar-major order, with boundaries assigned arbitrarily up to null sets. On each cell a label gets probability one, except for listed cells with four nonnegative integer weights of sum $10^13$. Denote this raw partition by $h_j$. Set
$ e_j = E[h_j Phi], quad K = E[Phi Phi^top] =
  1/15 mat(4,2,0,0,0;2,4,0,0,0;0,0,1,0,0;0,0,0,1,0;0,0,0,0,1). $
Here $E x^4=1/5$ and $E x^2 y^2=1/15$ by rotational invariance. Let $Delta$ be an outward upper bound for every absolute component of every $e_j$, and put $eta=61 Delta$. With $l$ used labels define, on these labels only,
$ g_j = (h_j + eta - e_j^top K^(-1) Phi)/(1+l eta). $
Unused labels stay zero. The sum of absolute entries of $K^(-1)$ is 60 and each component of $Phi$ has modulus at most one, so all responses are nonnegative. They sum to one since $sum_j e_j=0$. The correction gives $E[g_j Phi]=0$ exactly. By parity the quadratic correction has no first moment. Thus for each used label it remains to check
$ N_j dot mu_j >= r (E h_j + eta), quad mu_j=E[ell h_j]. $

== Why corners suffice
For the third and fourth labels the verifier requires respectively $mu_(3,y)>=0$ and $mu_(4,y)<=0$. At fixed latitude, the variable part of the scalar product is $A sin t + B cos t$ with $A>=0$, $0<=t<=pi$. Its minimum occurs at an endpoint because any strict interior extremum is a maximum. At fixed azimuth the remaining latitude dependence is a sinusoid on an interval of length at most $pi$. Positive endpoints force its minimum to occur at an endpoint as well. The same argument applies to the first pair. This proves the corner test, including degenerate intervals. The exact replay in Section 9 checks all leaves. No assumption of continuity of a chosen partition across different boxes is needed.

#pagebreak()
= An exact test for quadratic response functions

The largest-eigenvalue test on page 1 is convenient but can be conservative. Fix $k>0$ and a setting with nonzero Bloch vectors. Consider all responses of the form
$ f_i = w_i (ell^top B_i ell + k n_i dot ell), quad "tr" B_i=3, quad sum_i w_i B_i=I_3, $
where $B_i$ are real symmetric matrices. These are precisely the degree-at-most-two responses with specified means and linear parts on the sphere. Combined with the moment lemma they give locality through $v=0.49 k$, capped at one. Different settings may use different $k$ above the required value by mixing with constant responses.

#note[*Criterion.* Such responses exist exactly when there are positive numbers $delta_i$ for which
$ A_i = 1/2 (delta_i I_3 + k^2/delta_i n_i n_i^top), quad
"tr" A_i <= 3, quad sum_i w_i A_i <= I_3. $
Matrix inequalities use the positive semidefinite order. For a zero Bloch vector use $A_i=0$ instead.]

*Construction.* For every unit vector, $ell^top A_i ell >= k abs(n_i dot ell)$ by the arithmetic-geometric mean inequality. Put $R=I_3-sum_i w_i A_i$ and $s_i=3-"tr" A_i$. Since $sum_i w_i s_i="tr" R$, use
$ B_i = A_i + s_i R/("tr" R) $
when $"tr" R>0$, and $B_i=A_i$ otherwise. This gives the required traces, sum and nonnegativity.

*Necessity.* Fix an index, dropping the subscript. Nonnegativity at antipodal points gives $ell^top B ell >= k abs(n dot ell)$. For any $X>=0$ of trace one,
$ "tr"(B X) >= k sqrt(n^top X n). $
Indeed, among positive semidefinite trace-one matrices with the same value of $n^top X n$, all extreme points have rank one. On a support of rank at least two, a symmetric perturbation has at least three free entries and only two linear equalities. A nonzero such perturbation of either sign is possible for small magnitude. Decompose $X$ into extreme points and use the common value of the square root.

If $n != 0$, minimize the difference of the two sides over all trace-one $X>=0$. At a minimizer $X_0$ the number $s=n^top X_0 n$ is positive, since otherwise mixing in a small mass on the direction of $n$ decreases the difference by order square root of that mass. The directional derivative toward every $X$ gives
$ "tr" ((B - k/(2 sqrt(s)) n n^top) X) >= "tr"(B X_0) - k sqrt(s)/2 >= k sqrt(s)/2. $
Choosing $delta=k sqrt(s)$ gives $B>=A$. For $n=0$ simply use $B>=0$. Taking traces and summing proves necessity.

#foot[The companion program `criterion.py` checks rational witnesses using all principal minors of the residual matrix. It includes twelve irregular four-outcome examples beyond the test of Section 1.]

#pagebreak()
= Three outcomes from the weights alone

For a rank-one three-outcome setting we can decide Section 5 exactly at $k_0=13749/9800$, with no search. Let $v_i=w_i n_i$, $sum_i v_i=0$ and set
$ t_i = 1/2 sum_j w_j^2-w_i^2, quad p=t_1 t_2 t_3, quad Z=t_1 t_2+t_2 t_3+t_3 t_1. $
#note[*Test.* If $2 k_0 max_i w_i >1$, this response class fails. Otherwise it works exactly when $p >= k_0^2 Z^2$. For example, weights $(0.32,0.33,0.35)$ pass. Failure says nothing about other local models.]

*Geometry.* Nonnegativity at antipodal points implies $1 >= k_0 sum_i w_i abs(n_i dot ell)$. Taking $ell=n_j$ and using centering proves the first test. Now $w_i<=1/(2 k_0)<0.357$, so $w_i^2<(1-w_i)^2/2 <= sum_(j != i) w_j^2$ and $t_i>0$. Put
$ alpha_i=sqrt(p)/t_i, quad S=sum_i alpha_i=Z/sqrt(p), quad b_i=alpha_i/S. $
For distinct indices $i,j,l$ we have $v_j dot v_l=-t_i=-alpha_j alpha_l$. Since the Gram matrix has zero row sums, it equals $S "diag"(alpha)-alpha alpha^top$. Hence $w_i=S sqrt(b_i(1-b_i))$. If $b_i>=1/2$, concavity of $F(b)=sqrt(b(1-b))$ bounds the sum of the other two $F$ values by $sqrt((1-b_i)(1+b_i))$, implying $w_i >= 1/(1+sqrt(3))>0.357$. Thus every $b_i<1/2$.

*Upper bound.* The Gram identity implies $sum_i v_i v_i^top/b_i = S^2 P$, where $P$ projects onto their plane. Indeed the Gram matrix of $v_i/sqrt(b_i)$ is $S^2$ times the projector perpendicular to the vector with entries $sqrt(b_i)$. Choose unit vectors $y_i$ with $sum_i b_i y_i=0$, possible by the triangle inequalities. The linear map $L v_i=b_i y_i$, extended by zero on the normal, is well defined since the only relation is centering. Then $S^2 "tr"(L^top L)=sum_i norm(L v_i)^2/b_i=1$. Use $X=S^2 L^top L$ in Section 5 and sum with weights to obtain
$ 1 >= k sum_i sqrt(v_i^top X v_i)= k S. $

*Construction.* Suppose $k=1/S >= k_0$. Since $k=sum_i F(b_i)<=sqrt(2)$, concavity also forces $b_i>1/5$ for each index. Otherwise $k<=F(1/5)+2F(2/5)<k_0$. Set $delta_i=b_i/w_i=k sqrt(b_i/(1-b_i))$. They lie between $k_0/2$ and $sqrt(2)$, giving $3 delta_i(2-delta_i)>=k^2$. The weighted sum of the matrices $A_i$ equals $(I_3+P)/2$. Thus the test is sharp in this class, and $delta_i$ are rational for rational weights since $b_i=p/(Z t_i)$.

#pagebreak()
= A family of asymmetric three-outcome settings

Let $2/5 <= c <= 11/20$, put $s=sqrt(1-c^2)$ and take directions and weights
$ n_0=(-1,0,0), quad n_(plus.minus)=(c,plus.minus s,0), quad
 w_0=c/(1+c), quad w_(plus.minus)=1/(2(1+c)). $
This family contains the regular trine at $c=1/2$. Write $H=1-2c^2$. For the response class in Section 5 the exact largest linear coefficient is
$ k(c) = sqrt(H)/(1-c). $

== Achievability
Use $delta_0=c/(1-c)$ and $delta_(plus.minus)=H/(1-c)$. They have weighted average one. Direct substitution gives
$ k(c)^2 sum_i (w_i n_i n_i^top)/delta_i = "diag"(1,1,0). $
Thus $sum_i w_i A_i="diag"(1,1,1/2)$. The scalars lie in $[2/3,4/3]$ on the stated interval and $k(c)^2<=2$. It follows from $3 delta_i (2-delta_i)>= 8/3$ that the individual trace constraints hold. The construction applies in every rotated frame.

== Optimality within the quadratic class
The necessity argument in Section 5 gives, for any positive semidefinite trace-one $X$,
$ 1=sum_i w_i "tr"(B_i X) >= k sum_i w_i sqrt(n_i^top X n_i). $
Take $X="diag"(d,1-d,0)$, $d=c^2/H in [0,1]$. The three square roots are $c/sqrt(H)$, $sqrt(H)$ and $sqrt(H)$. Their weighted average is $(1-c)/sqrt(H)$, proving the matching upper bound. This optimality concerns only the specified response functions.

== A rigorous exclusion interval
With $q=(9800/13749)^2$, locality at the target is guaranteed whenever
$ q(1-2 c^2) >= (1-c)^2, quad "or equivalently" quad
 (1-sqrt(q(2q-1)))/(1+2q) <= c <= (1+sqrt(q(2q-1)))/(1+2q). $

#note[The endpoints are approximately $0.4511343651$ and $0.5408759231$. In particular $0.452 <= c <= 0.540$ is safe, with arbitrary independent rotations and choices of $c$ across settings. At $c=0.54$ this proves locality through $v=0.49 sqrt(1-2c^2)/(1-c) approx 0.687705$. The simpler test on page 1 reaches only $0.666806$ there.]

#pagebreak()
= How close is the moment constant to optimal?

This section limits the auxiliary construction. It imposes no upper bound on the physical visibility attainable with other local models. Let $r_star$ denote the largest constant for which the moment lemma holds for every centered list. Consider an equal-weight trine $N_i$ in the equator and put $t_i=N_i dot ell$, $rho^2=x^2+y^2$.

The prescribed first moments and the isotropic second moments imply, for $1<c<2$,
$ r <= E max_i {t_i-c(t_i^2-rho^2/2)}. $
Indeed the same expression averaged with weights $g_i$ instead of taking the maximum has expectation $r$. Denote the ordered projections by $t_(1)>=t_(2)>=t_(3)$. The smallest cannot beat the second since $t_(2)+t_(3)=-t_(1)<=0$. The second beats the first exactly when $-t_(3)>1/c$, up to ties. This change occurs within three disjoint spherical caps around the antipodes of the trine directions.

== Evaluating the bound
The nearest trine sector has azimuth in $[-pi/3,pi/3]$ relative to its axis. Integrating there with $E rho=pi/4$ and $E rho^2=2/3$ gives
$ E t_(1) = (3 sqrt(3))/8, quad E(t_(1)^2-rho^2/2) = sqrt(3)/(4pi). $
In a cap write $z'=-t_(3)$. At fixed $z'$ the other two projections differ in absolute value by $sqrt(3) sqrt(1-z'^2) abs(cos phi)$ with uniform transverse angle $phi$. The density of $z'$ on each axis is $1/2$. Thus the right-hand side is
$ F(c) = (3 sqrt(3))/8 - (c sqrt(3))/(4pi) + (3 sqrt(3))/pi integral_(1/c)^1 sqrt(1-w^2)(c w-1) dif w. $
Differentiation gives $F'(c)=sqrt(3)/pi ((1-c^(-2))^(3/2)-1/4)$. Choose $u=sqrt(1-4^(-2/3))$ and $c=1/u$. Evaluating the integral yields
#note[$ 0.49 <= r_star <= (3 sqrt(3))/8 - (3 sqrt(3))/(2pi)(arccos u-u sqrt(1-u^2)) approx 0.4905230231. $]

The upper endpoint is attained for this particular trine. Assign each point to a maximizing label in the score above. Rotations give equal masses and equal out-of-plane second moments. Reflections kill cross moments in the frame of each label and align the first moments with its axis. The derivative vanishes at the chosen $c$ (ties have area zero), so each label has equal second moments in both in-plane directions. This gives isotropy and the stated first-moment ratio. Whether the same ratio works for all lists is left open.

#pagebreak()
= Verification and an illustrative Bell test

#labeltxt[EXACT REPLAY  /  PYTHON STANDARD LIBRARY]
#v(4pt)
#block(fill:rgb("#f2f5f7"),inset:9pt,width:100%)[#text(size:10pt)[`python3 -I verify_cover.py sharp.json.gz 490`]]

The verifier rebuilds every box and integrates the nine functions $(1,x,y,z,Phi^top)$ on each cell. In polar coordinates this separates into polynomial trigonometric primitives, recorded in `primitives`. For instance the polar factor for $x^2$ is $sin^3 theta$, with primitive $-cos theta + cos^3 theta/3$. Each integral uses the normalized surface element $sin theta dif theta dif phi/(4pi)$.

For interval endpoints the code uses rational degrees, the Machin formula for $pi$ with alternating-series enclosures, and sine and cosine Taylor polynomials of degrees 51 and 50 on $[0,pi/2]$. Both errors are at most $2^51/51! < 10^(-33)$. Operations are rounded outward on an integer grid of step $10^(-33)$. The LP used to discover tables plays no role in accepting them.

*Replay result.* There are 3,400 leaves, with 1,278 exclusions and 2,122 covered boxes using 1,640 distinct tables. All support inequalities have slack exceeding $1.88 times 10^(-7)$ before division by the common normalization. This finishes the computer-assisted proof of the moment lemma.

== An independent check on conventions
The supplied example uses four binary axes $q/sqrt(3)$, with $q in {plus.minus 1}^3$ of sign product $+1$. Each of twelve trines is indexed by ordered distinct Cartesian axes $i,j$ and a sign $d$. Its vectors are $-d e_i$ and $(d e_i plus.minus sqrt(3)e_j)/2$. For binary result $a=plus.minus 1$ the three coefficients are
$ a (d q_i, -(d q_i+3q_j)/2, -(d q_i-3q_j)/2). $
Maximizing over the 16 binary words gives 36. The singlet expression is $(24+8 sqrt(3))v$, hence $26.02438662…$ at the target. The official checker returns L0, 0/100 for this example. Only the separate table verification establishes the class-wide result.

== Context and attribution
#foot[The problem is #link("https://openrsi.foundation/openrsi-physics/#task-frontier-werner-povm-bell")[Physics Commons 104] from #link("https://huggingface.co/datasets/OpenPhysics-Bench/frontier-werner-povm-bell")[OpenPhysics-Bench]. For projective Bell models see #link("https://arxiv.org/abs/2302.04721")[Designolle et al. (2023)]. For the related steering and compatibility thresholds see #link("https://arxiv.org/abs/2309.09960")[Zhang and Chitambar] and #link("https://arxiv.org/abs/2309.12290")[Renner]. Those results are background. The proof here is self-contained apart from standard mathematical facts and its supplied certificate. This draft was developed with OpenAI Codex. Independent scientific review is pending.]
