#set document(title:"An exact one-sided detection threshold for six icosahedral spin measurements", author:"Denis Titov",keywords:("Bell nonlocality","spin singlet","detection efficiency","zonotope"))
#let ink=rgb("#172b40")
#let green=rgb("#00665c")
#let grey=rgb("#516a7a")
#let sans="Arial"
#let mini(body)=text(font:sans,size:8.9pt,fill:grey,body)
#set page(paper:"a4", margin:(top:23mm,bottom:22mm,left:24mm,right:24mm),
header:context [#mini[DENIS TITOV #h(1fr) QUANTUM INFORMATION #h(6pt) / #h(6pt) 7 DECEMBER 2026] #v(-4pt) #line(length:100%,stroke:.5pt+rgb("#bbc9cf"))],
footer:context [#line(length:100%,stroke:.5pt+rgb("#bbc9cf")) #v(-1pt) #mini[PC-852 #h(5pt) / #h(5pt) SUBMISSION FOR REVIEW #h(1fr) #counter(page).display("1") #h(3pt) / #h(3pt) #counter(page).final().at(0)]])
#set text(font:"Libertinus Serif",size:12.2pt,fill:ink,lang:"en")
#set par(justify:true,leading:.62em,spacing:.97em)
#set heading(numbering:"1.")
#show heading.where(level:1): it => block(above:11pt,below:9pt)[#text(font:sans,weight:"bold",size:16pt,fill:green)[#counter(heading).display() #h(4pt)#it.body]]
#show heading.where(level:2): it => block(above:11pt,below:6pt)[#text(size:13.0pt,weight:"bold",fill:ink)[#it.body]]
#show link: set text(fill:green)
#show math.equation.where(block:true): set block(above:.75em,below:.75em)
#let note(body)=block(width:100%,inset:(left:11pt,right:11pt,top:8pt,bottom:8pt),stroke:(left:1.7pt+green),fill:rgb("#eff7f5"),body)
#let sub(body)=text(font:sans,size:10pt,fill:grey,body)
#let ref(n,body)=block(inset:(left:0pt),above:.55em,below:.55em)[#set par(hanging-indent:21pt,justify:false)
#text(size:10.5pt)[#box(width:21pt)[#text(fill:green)[#n]]#body]]
#v(2mm)
#text(font:sans,fill:green,size:9.7pt,weight:"bold")[BELL NONLOCALITY #h(7pt) / #h(7pt) ONE LOSSY DETECTOR]
#v(1mm)
#block(width:100%)[#set par(leading:.32em,justify:false)
#text(size:23pt,weight:"bold")[An exact one-sided detection threshold for six icosahedral spin measurements]]
#text(size:13pt)[Denis Titov] #h(7pt) #sub[DTitovAI · AI-assisted proof for independent review]
#v(1.5mm)
#note[*Result.* For a singlet emitted on every trial, fix the six icosahedral axes at the lossy end and allow every projective spin direction at the perfect end. The critical efficiency is $eta_0 = 0.63509207805479045 dots$. A Bell inequality proves the upper bound. An explicit local model attains it for these six axes. With unrestricted axes the same number is an upper bound. The all-directions threshold and the equal-detector problem remain open here.]

= Experiment and bound
Use $0$ for a missed detection. Alice measures spin along $x_i$ at efficiency $eta$, while Bob measures along $y$ with unit efficiency. For each detected sign $b=plus.minus 1$, the target satisfies
$ P(a,b|i,y)=eta (1-a b x_i dot y)/4 quad (a,b in {+1,-1}), $
$ P(0,b|i,y)=(1-eta)/2, quad P(a,0|i,y)=0 quad (a in {-1,0,1}). $
Every trial counts. A local model can use setting-dependent responses to a common random variable whose distribution is independent of both settings.

Set $phi=(1+sqrt(5))/2$. The rows of $X$ are the unit vectors obtained by dividing these ordered vectors by $sqrt(2+phi)$:
$ (0,1,-phi), (0,1,phi), (1,-phi,0), (1,phi,0), (phi,0,-1), (phi,0,1). $
Write $X X^T=I+S/sqrt(5)$. The diagonal of $S$ is zero, all off-diagonal entries are $plus.minus 1$, and $S^2=5I$. Define
$ l_2=sqrt(2-2/sqrt(5)), quad l_3=sqrt(3+2/sqrt(5)), quad l_6=1+sqrt(5). $
The two independent parts of the proof meet at
$ eta_0=48/(30 l_2+30 l_3+12 l_6-54). $
For context, Brunner et al. [1] gave $2/3$ as an upper bound. Pál and Vértesi [2] reported approximately $0.6520$ for $A_(44)$. Pirinen [3] gives an all-directions lower bound $5000/9057$. The bound here follows from a different inequality with six settings for Alice and 51 for Bob. It leaves the optimum of $A_(44)$ undetermined.

#pagebreak()
= A Bell inequality with 51 columns
For any real six-vector $v$, put $k(v)=v^T v$ and $t(v)=v^T S v$. List the nonzero vectors in $\{-1,0,1\}^6$ with first nonzero entry positive. Keep three classes, giving each vector the following weight.
$ (k,t)=(2,-2) space "with weight" space 2, quad (3,2) space "with weight" space 1, quad (6,10) space "with weight" space 2. $
Denote the resulting set by $V$ and the weights by $w_v$. There are respectively 15, 30 and 6 vectors. For each $v$, Bob measures along the corresponding unit vector
$ y_v=(X^T v)/l_(k(v)), quad norm(X^T v)^2=k(v)+t(v)/sqrt(5). $

== Classical bound
Let $A_i$ and $B_v$ be the signed detector outputs, with zero retained. Consider the linear functional of the observed probabilities
$ cal(B)=-sum_(v in V) w_v sum_(i=1)^6 v_i chevron.l A_i B_v chevron.r -9 sum_(i=1)^6 chevron.l A_i^2 chevron.r . $
For a deterministic Alice string $a$, maximizing over Bob's responses gives
$ f(a)=sum_(v in V) w_v abs(v^T a)-9 k(a). $
Indeed each $B_v$ can be chosen separately to give the absolute value. Even permitting $B_v=0$ leaves this maximum unchanged. Exhausting the $3^6$ strings gives the following maxima in order of $k(a)=0,1,...,6$:
$ 0, quad 28, quad 40, quad 48, quad 48, quad 48, quad 48. $
The maximum is attained on 262 strings. Since a local law on these finite inputs is a mixture of deterministic strategies, $cal(B) <= 48$. This small calculation can be checked with the upper-only command on page 5. It is independent of the converse.

== Singlet value
The singlet law gives $chevron.l A_i B_v chevron.r = -eta x_i dot y_v$ and $chevron.l A_i^2 chevron.r = eta$. Put $Q=30 l_2+30 l_3+12 l_6$. Summing the projections yields
$ cal(B)=eta (sum_(v in V) w_v norm(X^T v) -54)=eta (Q-54). $
Thus every $eta>eta_0$ gives a strict violation. In particular $eta_0 < 7/11 < 2/pi$. A known planar model at $2/pi$ [3, p. 8] follows by drawing a uniform unit vector $u$ on a circle, using Bob's sign along $u$ and letting Alice report the opposite sign with probability $abs(x_i dot u)$. For planar axes, the mean click rate is $2/pi$ and the correlation is $-(2/pi) (x_i dot y)$. Indeed the circle average of $u space "sign"(y dot u)$ is $(2/pi) y$. Antipodal symmetry supplies the unbiased marginals. The six-axis construction separates the spherical and planar problems.

#pagebreak()
= A matching model on the six axes
The perfect party can use any unit direction $y$. Construct four lists $G_j$ from the same ternary strings, again retaining one of each antipodal pair. Select, in order, the types
$ (4,4), quad (3,6), quad (4,8), quad (5,8), $
of respective sizes 30, 10, 15 and 30. Write $L=(1,l_2,l_3,l_6)^T$ and define the column of unnormalized masses $mu=B L/8$, where
$ B=mat(3,45,-15,-6; -30,-10,-10,20; -36,0,60,-24; 54,-30,-30,12). $
All masses are positive. Approximately they are $0.16224$, $0.55905$, $0.59252$ and $0.26075$. Their sum is $(Q-54)/48=1/eta_0$. Give each $a in G_j$ weight $r_a=mu_j / abs(G_j)$. For each coordinate $i$, the class means of $abs(a_i)$ are $(20,15,20,25)/30$. Their product with $mu$ gives $sum_a r_a abs(a_i)=1$.

== The geometric inclusion
Consider the centrally symmetric polytope
$ Z = { sum_a r_a a h_a : -1<=h_a<=1 }. $
We claim $X y in Z$ for every $norm(y)<=1$. By separation of convex sets this is equivalent to the support inequalities
$ sum_a r_a abs(z^T a) >= norm(X^T z) quad "for every" space z in RR^6. $
Page 4 gives an exact finite proof of this claim. To see why it suffices, choose coefficients $h_a thin (y)$ representing $X y$. They may be chosen measurably. For example, triangulate $Z$, fix one lift of every vertex of the triangulation to the coefficient box, and interpolate affinely on each simplex.

== Common randomness and responses
Draw a line representative $a$ with probability $eta_0 r_a$ and an independent fair sign $sigma$. Alice returns $sigma a_i$. Bob returns $plus.minus 1$ with conditional mean $-sigma h_a thin (y)$. Then Alice clicks with probability $eta_0$, both means vanish, and
$ chevron.l A_i B_y chevron.r =-eta_0 sum_a r_a a_i h_a thin (y)=-eta_0 x_i dot y. $
The fair sign makes Bob unbiased on missed events and on detected events. In particular, for detected signs $r,s$, the corresponding cell equals $(eta_0+r s chevron.l A_i B_y chevron.r)/4$. The two missed cells each have mass $(1-eta_0)/2$. Independent extra thinning of Alice's clicks covers every smaller $eta$. This establishes sharpness for the specified six axes.

#pagebreak()
= Finite verification of the inclusion
The 85 generators span six dimensions, as checked by rational elimination. The face exposed by a nonzero normal $z$ is a translate of the sum of segments whose generators are orthogonal to $z$. All other segments contribute a fixed endpoint. A facet therefore supplies five linearly independent generators perpendicular to its normal. It suffices to check its normal because a full-dimensional polytope is the intersection of its facet half-spaces.

== Enumerating the normals
The program #raw("rays.cpp") visits all 32,801,517 five-subsets. It computes the six signed maximal minors of their row matrix by successive exterior products. The six minors, with alternating signs, give a vector orthogonal to the five rows by expansion of a determinant with a repeated row. Exactly 30,527,286 subsets have rank five. Divide each nonzero vector of minors by its positive gcd and orient its first nonzero component positively. This leaves 742,032 distinct directions. The other sign gives the same support test.

Each minor has magnitude at most $5^(5/2) < 56$ by Hadamard's bound. The base-128 integer encoding of the six shifted components is injective and fits in 42 bits. The counting and minor calculations do not rely on floating-point arithmetic.

== Exact and strict comparisons
For each direction $z$, form the four-component row $u$ of 30 times the class averages of $abs(z^T a)$. These are integers because the class sizes divide 30. The support is $u B L/240$ and its target is $sqrt(k(z)+t(z)/sqrt(5))$. Define
$ M=mat(20,15,20,25;24,18,20,22;36,33,40,43;60,60,60,70). $
The identity $M B=240 I$ proves equality whenever $u$ is row $j$ of $M$ and $(k,t)$ is the corresponding entry of
$ (1,0), quad (2,-2), quad (3,2), quad (6,10). $
The respective counts are 6, 15, 30 and 6. Thus there are 57 equality directions among the facet normals up to sign. For every other direction the support exceeds its target by more than $0.028$ at the stated primitive normalization.

For the strict comparisons the program uses $D=10^18$ and bounds $1/sqrt(5)$ between $floor(sqrt(D^2/5))/D$ and the next grid point. It encloses each length by integer square roots, rounds the support down term by term according to the sign, checks positivity, and squares against an upper bound on the squared target. The same intervals enclose $eta_0$ strictly between $0.63509207805479045$ and $0.63509207805479046$.

#pagebreak()
= A second use of the same coefficients
In a prepare-and-measure test [4, 5], a sender selects one of 51 preparations. A receiver chooses one of six binary measurements. All missed detections are assigned $+1$. Form the matrix $C$ with rows $epsilon_v w_v v^T J$, where $J="diag"(1,-1,-1,-1,-1,-1)$. The following signs, in lexicographic order on $V$ with $-1 < 0 < 1$, give every column sum 9.
#align(center)[#text(font:"Courier New",size:10pt)[#raw("-+-++--+----+++-+--+---+++++++++-+++---++++-+-++---")]]

The score is $sum_(v,i) C_(v i) E_(v i)$, with $E$ the mean assigned output. For a classical bit the receiver’s two deterministic strings are $p,r in {plus.minus 1}^6$. Set $a=(p-r)/2$, $b=(p+r)/2$. The sender's best score is
$ sum_v max(C_v p,C_v r)=9 sum_i b_i+sum_v w_v abs(v^T J a) <= 54+48=102, $
using $b_i<=1-abs(a_i)$ and page 2. Equality is achieved by choosing $J a$ to maximize $f$ and taking $b_i=1-abs(a_i)$. A qubit with measurement axes $J X$ and preparation vectors $epsilon_v y_v$ attains $Q$. At efficiency $eta$ the score is $eta Q+(1-eta)54$. Hence the threshold is $48/(Q-54)$ and $K_D >= (Q-54)/48 > 11/7 > pi/2$ in the convention of [4, 5].

*Optimality for this matrix.* For unit measurement vectors let $G$ be their Gram matrix after undoing $J$. The qubit score is at most $sum_v w_v sqrt(v^T G v)$. The tangent inequality at $G_0=X X^T$ gives an upper bound $Q/2+"tr"(H G)/2$, where
$ H=sum_v w_v (v v^T)/l_(k(v)) = c I+d S, quad
  c=10/l_2+15/l_3+12/l_6, quad d=-2/l_2+2/l_3+4/l_6. $
Here $c>18$, $d>0$ and $S^2=5I$. Thus $H <= (c+sqrt(5)d) I=(Q/6) I$, with equality on the range of $X$. With $m$ constant measurements, set their vectors to zero and add at most $9m$ to the score. The bound becomes $Q/2+(6-m)Q/12+9m <= Q$. This covers all binary qubit effects by convexity, since extreme effects are projections. The optimum concerns this witness alone.

#v(1mm)
#text(font:sans,weight:"bold",size:12pt,fill:green)[Reproduction and sources]
#block[#set text(size:10.5pt)
Run #raw("python3 -I -B verify.py --upper-only") for both inequalities or #raw("python3 -I -B verify.py") for the full converse with a C++17 compiler. The checker is local. This draft has received no independent referee decision. AI assistance included search, drafting and verification code.]
#ref[1][N. Brunner et al. (2007). #link("https://arxiv.org/abs/quant-ph/0702130")[Detection loophole in asymmetric Bell experiments].]
#ref[2][K. F. Pál and T. Vértesi (2009). #link("https://arxiv.org/abs/0810.1615v4")[Quantum bounds on Bell inequalities], §VI.]
#ref[3][E. Pirinen (2026). #link("https://doi.org/10.5281/zenodo.24848061")[Local models for the lossy singlet], preprint, 4 December.]
#ref[4][P. Diviánszky et al. (2023). #link("https://doi.org/10.1038/s41598-023-39529-0")[Certification of qubits in the prepare-and-measure scenario], Sci. Rep. 13, 13200.]
#ref[5][E. Zambrini Cruzeiro (2026). #link("https://arxiv.org/abs/2611.37926v1")[Facets and detection efficiency of prepare-and-measure correlations], §IV B 2. The ten-preparation construction gives approximately 0.637384.]
