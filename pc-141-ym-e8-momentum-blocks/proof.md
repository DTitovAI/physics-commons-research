# From periodic plaquette data to whole momentum blocks and a shifted spectral law

Denis Titov · Independent researcher · PC-141 · [YM-E8](https://openrsi.foundation/openrsi-physics/yang-mills/YM-E8/) · Partial result

**Main result.** On finite four-dimensional Wilson tori at weak coupling, the periodic-to-vacuum comparison for microscopic scaled patches extends to a uniform **operator-norm** comparison between any two spatial momentum sectors after time padding. For a centered plaquette, a resolved spectral transition law follows for the whole low-energy input space at a fixed momentum. The output density starts at the input energy. Every individual input in the specified band reaches a growing number of distinct spatial momenta (W9). This includes coherent superpositions within the sector, without a bound on its dimension, a purity threshold or a gap assumption.

Part I contains the Wilson results. Part II gives an independent trace criterion for more general insertions, and upper and lower bounds on the number of marks needed for its robust version. For the complete physical generating family the conditions of Part II remain unproved. All energies in Part I are in **lattice units**. A fixed physical time interval is outside the spectral scaling result on a logarithmic trajectory.

# Part I. Wilson transfer

## W1. Setting and results

Use the normalization of [Huai-Ming Yu and Qingyun Qian, #4762](https://github.com/OpenRSI-Foundation/physics-commons/issues/4762), hereafter [YQ, pinned text](https://raw.githubusercontent.com/hmyuuu/OP/0a4e194404d911bc078cf221c05dbbe819e74731/problems/PC-141-YM-E8/proof.md). We specify the inputs from that work and give the estimates used below. On a four-torus with spatial vertex count $V$ and time length $M$ use probability Haar measure and weights
$$
 \exp(-b E(U_p)),\qquad E(U)=1-\operatorname{ReTr}(U)/d_0
                  =\|U-I\|^2/2 .
$$
The compact simple gauge group has a fixed faithful unitary realization of size $d_0$, Lie algebra dimension $D_G$ and real inner product $\operatorname{ReTr}(X^*Y)/d_0$. Let $b$ be sufficiently large,
$$
 L=\lfloor b^{1/28}\rfloor,\qquad \alpha=\sqrt{\log L/L}.
$$
All four sides are at least $2L$. Constants may depend on the group, representation and fixed patch complexity.

Let $T$ be the positive physical transfer divided by its top eigenvalue, $H=-\log T$, and $\Pi_p$ the exact projection for spatial momentum $p$ on the finite translation group. Denote the normalized periodic reading at $M$ by $\mu_M$. Use a fixed finite number of patches of fixed shapes consisting of plaquettes and paths of bounded lattice length, translated independently. Use the tuple of matrices $\sqrt b\,U_\gamma(U_p-I)U_\gamma^*$ transported to common bases within patches, with functions invariant under conjugation separately at each base. The entire pattern fits into an unwrapped time slab of width $r\le M/2$, including the paths. Positions, relative displacements and momenta may vary. Denote by $A_f$ the slab with this mark and with the same per-step normalization as $T$, so $A_1=T^r$. A mark of width zero is a slice multiplier. Reflected products are treated as whole marks.

The transfer formulas used here follow by integrating temporal links between successive slices. The spatial weights split equally across their faces. The temporal factor is a convolution followed by vertex gauge averaging. It has positive Fourier coefficients on the physical space by expanding the exponential in tensor powers of the faithful representation and its conjugate, whose coefficients span a dense algebra. The kernel is strictly positive in configuration space, continuous and trace class by the positive character expansion. Thus the leading vector is simple, positive and translation invariant. Integer trace powers give the periodic integrals divided by the appropriate power of the top eigenvalue. Reversing the slab and conjugating the mark gives its adjoint. These statements also follow from YQ §2 and [Borgs–Seiler](https://doi.org/10.1007/BF01208780). The spectral argument can be restricted to the support of $T$.

**Theorem W1.** Let $h$ be any integer at least $\max(1,2r)$ and $u=h-r$. For **all** momenta $p,q$,
$$
 \left\|\Pi_p T^{u/2}(A_f-\mu_M(f)T^r)T^{u/2}\Pi_q\right\|
 \ \le\ C\,e_f(L).                                                 \tag{W1}
$$
For a bounded Lipschitz test of supremum and Lipschitz constant at most one, $e_f=\alpha$. For a polynomial of degree at most $d$ in the real coordinates with bounded coefficients,
$$
                  e_f=(\log L)^{(d+1)/2}/\sqrt L .
$$
On both sides of the unpadded difference one may instead project to energies $H\le E_*$ within the specified momenta, at cost of a factor $e^{uE_*}$ on the right. Indeed the inverse padding restricted to each band has norm at most $e^{uE_*/2}$.

In particular take $h=M$, project at zero momentum and use the $X$ of Part II (1). Its norm goes to zero for the displayed class. This conclusion holds for all invariant directions in the padded operator, even if the vacuum is lost in the periodic trace in the sense of vanishing relative weight. Taking a vacuum matrix element recovers the scalar comparison of YQ. No summation over a growing number of momentum sectors at unchanged cost is asserted.

**Theorem W2.** Let $X_p=b E(U_p)$ now denote a fixed spatial 12-plaquette multiplier (here the subscript is a face). Set $A=X_p-\mu_M(X_p)I$, $\kappa=D_G/(2\pi^4)$ and take positive integers $t\to\infty$ with
$$
                t^8(\log L)^{5/2}/\sqrt L\longrightarrow0,
$$
for example $t\le b^{1/500}$. Use any finite constant $c>0$ and projection $P=\Pi_q{\bf1}_{[0,c]}(tH)$ for **any** one momentum $q$. For every fixed $0\le l<z<\infty$,
$$
 \left\|t^8 P A\,{\bf1}_{[l,z]}(tH)\, A P
   - {\kappa\over 8!}\,P\left[(z-tH)_+^8-(l-tH)_+^8\right]P\right\|
 \longrightarrow 0 .                                               \tag{W2}
$$
Any choice of window endpoints gives the same limit. The output projection includes **all** momenta. The assertion is additive in operator norm, uniform in the input momentum. For $z>c$ the map $t^4{\bf1}_{[l,z]}(tH)A P$ restricted to the range of $P$ has squared minimum singular value at least
$$
 {\kappa\over 8!}\big[(z-c)^8-(l-c)_+^8\big]-o(1)>0                 \tag{W3}
$$
when the input space is nonzero. Thus for sufficiently large parameters the output window contains at least as many independent states as this input space. For $z\le c$ there is no such implication for the whole input.

## W2. A weighted scalar estimate

We detail the change to the scalar argument, since a bound on the mean alone does not control an operator. Let $m'$ be a multiple of $M$ and use periods of that length with the same spatial torus. Write $W=Vm'$. Choose translated copies of the pattern and its reflected conjugate, all unwrapped in this longer torus. Allow boundedly many copies per origin and per orientation, real parts or imaginary parts and arbitrary deterministic coefficients bounded by one. Each slot of a given shape then visits each face or path location at most a fixed number of times. For the real sum $J$ of these terms, each centered by **its own** length-$M$ expectation, we claim
$$
 \log\mathbb E_{m'}\exp(sJ)\le C W(\alpha^2+s^2),\qquad |s|\le1.      \tag{W4}
$$
For (W4) take bounded Lipschitz tests as in W1. This extends the free-box tilt of YQ §§3–5 to inhomogeneous weights and the short-torus reference.

Here are the relevant details of the comparison. Subdivide each cycle into vertex intervals of lengths between $L$ and $2L$ and use product boxes. With $J_B(b)$ the free Gaussian integral on the box with tree links removed and normalized Haar density at the identity, YQ (8)–(12) give the following estimates. We recall their derivation to identify where arbitrary weights enter.

* In a box with $v_B$ vertices choose a spanning tree with a connected boundary subtree and diameter $O(L)$. One can join boundary sites by shortest boundary paths to a corner in a breadth-first tree, then attach the interior along one coordinate. A fundamental cycle reduces by $O(L^2)$ plaquette moves by sorting coordinate steps. Tree gauge therefore controls each link displacement by $CL^2$ times the largest face displacement, and the same bound holds for a linear one-form in tree gauge in terms of its curl. In Lie algebra coordinates $U_e=\exp(x_e/\sqrt b)$ on the remaining $n_B$ edges the free integral is
$$
 J_B(b)=(j_0 b^{-D_G/2})^{n_B}\int \exp(-\|d_Bx\|^2/2)\,dx ,
$$
where $j_0$ is the local Haar density and $d_B$ the curl. Its image is the full box curl space and the gauge-fixed map is injective. The Gaussian curls are projected standard normals. In particular $J_B\ge e^{-C v_B\log L}$ by integrating unit edge balls.
* Call a box good when every scaled face displacement is at most $L^3$. On it $\max\|x_e\|\le CL^5$. Taylor expansion gives error $O(L^{10}/\sqrt b)=O(L^{-4})$ in each scaled curl, including transport by a bounded path inside the box. The action and Haar log-density cost at most $C v_B/L$ in total. The reverse chart includes Gaussian configurations with all curl norms at most $L^3/2$. The integral on a bad box is at most $e^{-L^6/2}\le J_B e^{-c_1 L^6}$, since $v_B=O(L^4)$.
* The unmodified partition function satisfies $\log Z\ge\sum_B\log J_B-CW\log L/L$. In the Gaussian integral restrict the $O(L^3)$ non-tree boundary edges to norm at most one. Each component has variance $O(L^4)$ by the linear cycle bound, so the joint covariance norm is $O(L^7)$. Restricting $O(L^3)$ independent standard normals to magnitude $c_2 L^{-5}$ achieves this with probability at least $e^{-C L^3\log L}$. Excluding the large-curl event above costs at most $CL^4 e^{-c_3 L^6}$. The original tree links are independent Haar variables after gauge fixing. Constrain boundary tree links within $1/(L\sqrt b)$ of the identity and crossing links within $1/\sqrt b$. This costs at most $CW\log L/L$ in negative log probability. The boundary tree diameter then ensures bounded action cost for every crossing face. This proves the lower bound. Dropping crossing actions gives the corresponding upper bound by the good and bad estimates.
* In the tilted upper bound drop crossing actions. For each bad-box set delete terms touching a bad box or crossing a box boundary within a patch. Even if different patches of one term are very far apart, at most $C(W/L+\sum_{\rm bad}v_B)$ terms are deleted by the bounded multiplicity per slot. The surviving terms may use independent tree gauges since each patch is invariant. Replace good curls by linear ones, extend the Gaussian integral, insert independent Gaussian boxes at the bad positions and restore the omitted terms in the Gaussian sum. Bounded tests and weights give a factor at most $\exp(CW/L)\prod_{\rm bad}\exp(Cv_B-c_1L^6)$ besides the product of free integrals. The bad-set sum is absorbed into $\exp(CW/L)$. Deterministic center constants may equivalently be subtracted after this calculation.

The resulting Gaussian sum is $C\sqrt W$-Lipschitz on standard normals, by Cauchy–Schwarz, the slot count and the contraction of the curl projection. Its centered log moment generating function is at most $CWs^2$. One proof subtracts an independent copy by Jensen, joins the copies by a quarter-circle rotation and uses Jensen on the integrated derivative. The velocity at each angle is an independent standard normal relative to the rotated point. This also proves the estimate for Lipschitz functions by smoothing.

For the mean, replace the box curl projection by the periodic projection. Changing $O(W/L)$ rows in the curl matrix changes the range projection by squared Hilbert-Schmidt norm $O(W/L)$: restricting the domain to the kernel of the difference gives a common image of at most that codimension in each range. Coupling with the same normals, the summed error is $O(W/\sqrt L)$ by bounded slot multiplicity. On the single length-$M$ torus this argument with a full translation sum and Jensen at $s=\pm\alpha$ shows that any one periodic test mean differs from its periodic Gaussian mean by $O(\alpha)$, as in YQ (14)–(15). To compare the Gaussian means on the two lengths change the long curl to the direct sum of length-$M$ curls. Only $O(W/M)$ rows change. Average the same coupling estimate over translations contained in one copy, at least half of all origins by $r\le M/2$. Translation invariance on each torus gives an individual mean error $O(M^{-1/2})$. Hence the total centering error in the log estimate is at most $CW|s|\alpha$. This proves (W4). All constants are independent of the repeat count.

## W3. From signed block products to the original cut

Let $B=A_f-\mu_M(f)T^r$ and let $B_\chi$ be its spatial translate average weighted by a character of modulus one. For given $p,q$, choose the character canceling the translation phase between their two spaces. Thus $\Pi_p B_\chi\Pi_q=\Pi_p B\Pi_q$. First estimate
$$
       K={1\over u+1}\sum_{i=0}^{u} T^i B_\chi T^{u-i}.               \tag{W5}
$$
The corresponding random functional $F$ on a slab of length $h$ is the weighted average of the centered mark over $V(u+1)$ spatial and temporal placements. There are at least $Vh/2$ slots. Take $n$ even with $nh$ a multiple of $M$, and alternate the slab and its adjoint. The trace of $(K^*K)^{n/2}$ equals $\operatorname{Tr}T^{nh}$ times the normalized periodic expectation of the product of the alternating functionals $F_i$. Endpoints are integrated once. Shared slice multipliers are allowed. In the sum over placements an origin can lie on two adjoining boundaries, which only changes a constant.

Put $v=Vh$. For each block $|F_i|\le|\Re F_i|+|\Im F_i|$. The exponential of the sum of these two absolute parts is bounded by the sum over their four sign choices. For any specified signs the coefficients of $v$ times the sum have bounded modulus since $h/(u+1)\le2$. Apply (W4) with an adjusted constant at a sufficiently small fixed multiple $s_0=c_4\alpha$ to get
$$
 \log\mathbb E_{nh}\exp\left(s_0 v\sum_i |F_i|\right)
     \le n\log4 + Cnv\alpha^2 .
$$
Since $V\ge(2L)^3$ and $h\ge1$, $s_0 v\alpha\ge1$ eventually. Jensen for the power $1/(s_0v\alpha)$ gives
$$
 \mathbb E_{nh}\exp\left(\sum_i |F_i|/\alpha\right)\le e^{Cn}.
$$
Use $x\le\alpha e^{x/\alpha}$ for $x\ge0$. Consequently
$$
 \|K\|^n\le\operatorname{Tr}(K^*K)^{n/2}
      \le\operatorname{Tr}T^{nh}\,(C\alpha)^n .
$$
Now send $n$ to infinity along the allowed multiples **at fixed lattice**. The last trace tends to one. This proves the operator bound for (W5). For bounded marks the kernels in the trace argument are dominated in absolute value by constants times the empty kernels, ensuring the required Hilbert-Schmidt products.

**Removing the time average.** In the eigenbasis of $T$, for log energies $x,y$ the ratio of the symmetric padding coefficient to the average coefficient is
$$
 \phi_{u+1}(x-y),\qquad
 \phi_m(w)={m\sinh(w/2)\over \sinh(mw/2)},\qquad \phi_m(0)=1 .
$$
This multiplier has norm at most one on operators, independent of dimension. Indeed the product formula for $\sinh$ gives factors
$$
 {1+a^2 w^2\over1+m^2a^2 w^2}
   ={1\over m^2}+{1-1/m^2\over1+m^2a^2w^2},\qquad a=(2\pi j)^{-1},\quad j\ge1 .
$$
The right side is a convex combination of the constant one and the characteristic function of a two-sided exponential law. Every finite product acts by an average of unitary conjugations. Pass to the limit in finite matrix compressions and use density. It follows that $\|T^{u/2}B_\chi T^{u/2}\|\le\|K\|$. This is an application of the classical positive-definite hyperbolic sine ratio. It does not invert arbitrary translates. Spatial compression proves (W1) for bounded Lipschitz tests.

**Polynomial tails in operator norm.** For any one positive face set $X=bE(U_p)$. A single insertion of $e^{X/4}$ padded to any integer slab length at least one containing the face has norm bounded uniformly. Here are details of the strengthening of the scalar exponential moment estimate in YQ §6.

First modify the coupling of this one face to $b/2$ at every time, with spatial location fixed. The ratio of the modified periodic partition sum to the unmodified one at any sufficiently long time length $n$ is at most
$$
           [Z(b/2)/Z(b)]^{1/V}\le C^n .
$$
For the first inequality disseminate the coupling change along each of the three spatial axes. At each stage, viewing that axis of length $a$ as time, the modified trace has the form $\operatorname{Tr}(D_1D_0^{a-1})$. For faces containing the axis $D_1$ is the one-step convolution with some positive couplings reduced, sandwiched by the usual spatial weights. For transverse faces it is $D_0^{1/2}F D_0^{1/2}$ for the positive multiplier $F$ of the changed slice. In either case the two operators are positive and the trace is at most $(\operatorname{Tr}D_1^a)^{1/a}(\operatorname{Tr}D_0^a)^{1-1/a}$ by trace Hölder. After three axes reduce the remaining couplings too, using nonnegative actions. For the second inequality use the same boxes above for $b$ and $b/2$. The Gaussian factor changes by $2^{D_G n_B/2}$ per box and both comparison errors are $O(nV\log L/L)$. The good-box bounds only require the coupling comparable to $L^{28}$.

Taking $n$-th roots and then $n\to\infty$ gives a uniform norm bound for the time-face modified step, or for $T^{1/2}e^{X/2}T^{1/2}$ for a spatial face. For a time face the smaller exponential is dominated in absolute kernel by the modified step. For a spatial face at an endpoint use $\|e^{X/4}T^{1/2}\|^2=\|T^{1/2}e^{X/2}T^{1/2}\|$ and its adjoint. It suffices to have half a step next to that multiplier. The remaining padding is a contraction. The same dissemination including the time axis gives $\mu_M(e^{X/2})\le C$ directly.

In applying this bound to (W5), all outside padding is in **integer** steps. Each placement of a polynomial tail is dominated in absolute kernel by a sum of single-face exponential insertions on that entire integer slab (with endpoints included). Indeed cut the polynomial off radially at tuple norm $R$, interpolating to zero at $2R$. The discarded absolute value is at most $C_d e^{-c_dR^2}\sum_p e^{X_p/4}$ since the squared tuple norm is twice the sum of the corresponding $X_p$. Kernel domination bounds the operator norm by testing absolute values of both vectors. The discarded periodic mean obeys the same order of bound. This proves a bound on the time **average** of the tails before the Schur contraction, without any positivity assumption on fractional powers as configuration kernels. The retained supremum plus Lipschitz constant is $O_d((1+R)^d)$. Choosing $R$ a sufficiently large multiple of $\sqrt{\log L}$ and using the contraction on the full average proves W1.

## W4. Output energy relative to the input energy

Fix an integer $j\ge1$, put $s=jt$ and consider the slab $A T^s A$ of width $s$ with the centering in W2. Its periodic value $C_M(s)$ satisfies
$$
                         t^8 C_M(jt)\ \longrightarrow\ \kappa j^{-8}. \tag{W6}
$$
This is the scalar calculation of YQ (19)–(20). We give the details for the time range used here. The Gaussian comparison above extends to polynomials in the scalar expectation by the same cutoff and the Gaussian tails. The boundedness of $\mu_M(X_p)$ follows from the exponential estimate. At each color the Gaussian 12-face covariance is the normalized momentum sum of
$$
 e^{is k_4}(Q_1+Q_2)/\sum_{\nu=1}^4 Q_\nu,\qquad Q_\nu=4\sin^2(k_\nu/2)
$$
with zero at the origin. This follows by projecting onto two-forms containing the Fourier difference vector. Replacing the sum by the Brillouin integral costs $O((1+s)/L)$ by bounding cells within twice the largest mesh diameter of zero directly and using the integrable gradient bound $C(s+1/|k|)$ elsewhere. The integral after the temporal Fourier coefficient is
$$
 \int {Q_1+Q_2\over 2\sinh w}\,e^{-s w}{d^3k\over(2\pi)^3},\qquad
 \cosh w=1+(Q_1+Q_2+Q_3)/2
$$
over the spatial Brillouin cube, by the geometric series. Multiplying by $s^4$ and scaling by $s$ gives $1/\pi^2$, since $w\sim|k|$ at zero, $w\ge c_5|k|$ and the limiting integral has integrand $(y_1^2+y_2^2)e^{-|y|}/(2|y|)$ with measure $d^3y/(2\pi)^3$. Gaussian pairing for half the squared norm gives $D_G/2$ times the square of the covariance. The scalar polynomial error is $O((\log L)^{5/2}/\sqrt L)$, and both this error times $t^8$ and the covariance quadrature error times $t^4$ vanish. This proves (W6).

Apply W1 with $r=s,h=2s,E_*=c/t$. The pattern fits eventually for every fixed $j$. Removing the padding costs at most $e^{jc}$, independent of mesh. Thus
$$
     \|t^8 P A e^{-jtH} A P -\kappa j^{-8} P e^{-jtH}P\|\to0 .      \tag{W7}
$$
In particular the empty slab here is $T^{jt}$, **not** the identity.

Define an operator-valued measure on output energy $y$ by $t^8 P A\,{\bf1}_{dy}(tH)\, A P$. The comparison measure is the functional calculus on the input range of $P$ of
$$
              {\kappa\over7!}(y-x)_+^7\,dy,\qquad x=tH|_P .
$$
Its Laplace transforms at positive integers agree with the right side of (W7) by direct integration. Multiply both measures by $e^{-y}$, then push forward by $u=e^{-y}$ to $[0,1]$. Their masses are bounded uniformly by (W7) at one. For every polynomial the integrals differ by $o(1)$ in norm by (W7). Uniform approximation and positivity extend this to fixed continuous real tests. The operators may vary in dimension.

To recover a bounded window undo the weight by $1/u$ on a compact neighborhood of its image away from zero. Bracket the cutoff by continuous upper and lower functions differing only in arbitrarily thin boundary strips. On the comparison side the norm of the strip mass goes to zero uniformly for $0\le x\le c$ by the displayed density. The same bracketing works at $y=0$ by a one-sided strip. Operator order gives norm convergence for the difference on the window. Integrating the density proves (W2). Its integral is decreasing in $x$ on the input band, giving (W3).

**Range of the result.** The estimates concern the full finite spatial transfer, without taking an infinite-volume subsequence or using a spectral gap. They concern scaled microscopic patches and a specific energy window. The finite-sector comparison is not a bound on the sum over all momenta. On the logarithmic trajectory $b\asymp\log(1/a)$, $ta\to0$ in W2. Thus this law at energies of order $1/t$ in lattice units does not control the lower edge on the physical scale $a$. It neither proves nor rules out a positive limiting physical gap. W1 gives literal vanishing of the comparison errors at fixed physical volume for its class whenever $b\to\infty$ and the side and span hypotheses eventually hold, and for bounded-total-weight superpositions at fixed complexity. Field normalizations, contact subtractions and arbitrary mixing required for the entire YM-D15 hierarchy are not supplied by this statement.

## W5. A growing lower bound on the number of independent output states

**Theorem W3 (multiplicity).** In W2 let $c<z$, put $\varepsilon_t=t^8(\log L)^{5/2}/\sqrt L$, and set $Q={\bf1}_{[l,z]}(tH)$. For sufficiently large parameters,
$$
 \operatorname{rank}Q\ \ge\
 {c_6\over\varepsilon_t^2}
 \max_q\operatorname{rank}(\Pi_q{\bf1}_{[0,c]}(tH)).                 \tag{W8}
$$
Moreover for every unit vector $v$ in any one such input space the nonzero output $w=QA v$ has
$$
 \sum_p\left({\|\Pi_p w\|^2\over\|w\|^2}\right)^2
                 \le C_7\varepsilon_t^2.                           \tag{W9}
$$
In particular at least $c_7 L/[t^{16}(\log L)^5]$ distinct output momenta occur. The constants may depend on the fixed window, $c$, group and representation. The bound diverges in the prescribed regime. It compares with the largest **single** initial momentum space, not with their sum.

**Proof.** Fix any nonzero subspace of the input space at momentum $q$, with orthogonal projection $P'$ and dimension $d$. The dimension is finite by compactness of $T$. For each spatial translate $A_x$ of $A$, form the block column operator $F$ from the direct sum of $V$ copies of that subspace to the transfer space with columns $t^4 A_x P'$. Consider the two positive Gram matrices
$$
              G=F^*QF,\qquad J=F^*e^{-tH}F.
$$
By (W2)–(W3) on the diagonal blocks, $\operatorname{Tr}G\ge c_8 Vd$ with $c_8>0$ independent of $q,d$ and the subspace. Since $Q\le e^z e^{-tH}$, ordered eigenvalues give $\operatorname{Tr}G^2\le e^{2z}\operatorname{Tr}J^2$. This avoids estimating discontinuous window cutoffs entry by entry.

Let $C_M(x,t)$ denote the spatially displaced **one-color Gaussian face covariance** of W4 at time $t$ (the discrete Fourier sum with spatial phase). The symbol here is distinct from the scalar connected Wilson value $C_M(s)$ in W4. Apply W1 to each pair of displaced marks with $h=2t$, then use the scalar Gaussian comparison of W4 before passing to a Brillouin integral. It holds uniformly at arbitrary offsets by the bounded patch multiplicity argument. Thus
$$
 \|J_{xy}\|\le C\left[t^8 |C_M(y-x,t)|^2+\varepsilon_t\right].
$$
The Fourier multiplier for the covariance is between zero and one. Parseval on the four-torus gives $\sum_x |C_M(x,t)|^2\le1$ at each lag, and hence the fourth powers also sum to at most one. The squared Hilbert-Schmidt norm of a block is bounded by $d$ times its squared norm. Therefore
$$
 \operatorname{Tr}J^2\le C d V(t^{16}+V\varepsilon_t^2)
     \le C' d V^2\varepsilon_t^2 ,
$$
since $V\ge(2L)^3$. Cauchy–Schwarz on the eigenvalues gives
$$
 \operatorname{rank}Q\ge\operatorname{rank}G
     \ge {(\operatorname{Tr}G)^2\over\operatorname{Tr}G^2}
     \ge c_6 d/\varepsilon_t^2 .
$$
For a one-dimensional input spanned by $v$, the columns of $QF$ are $t^4$ times translates of $w$ up to the scalar momentum phases of $v$. Character orthogonality shows that the eigenvalues of $G$ are $Vt^8\|\Pi_p w\|^2$ up to permutation. Their normalized sum of squares proves (W9). This also checks why simply counting the translated columns as different states would be invalid. $\square$

**Comparison.** [#4762](https://github.com/OpenRSI-Foundation/physics-commons/issues/4762) gives the microscopic scalar comparison and coefficient used here. [#6489](https://github.com/OpenRSI-Foundation/physics-commons/issues/6489) and [#9093](https://github.com/OpenRSI-Foundation/physics-commons/issues/9093) study weak-coupling plaquette correlations on larger scales in other limit settings. [#6542](https://github.com/OpenRSI-Foundation/physics-commons/issues/6542), [#7238](https://github.com/OpenRSI-Foundation/physics-commons/issues/7238) and [#8840](https://github.com/OpenRSI-Foundation/physics-commons/issues/8840) give occupied bands or estimates for translation grids. No improvement to their maximum distance or gap exponent is asserted. Here the added conclusions are the finite-torus operator comparison, the shifted law **for every vector in a single momentum sector below the stated cutoff**, and the resulting rank and momentum participation bounds for the unmodified spatial plaquette.

# Part II. Abstract trace certificates and sharp marked order

The notation in this part is local. In particular its symbol for a centered operator differs from the face variable of Part I.

## 1. Which quantity is estimated

The [E8 question](https://openrsi.foundation/openrsi-physics/yang-mills/YM-E8/) compares a periodic functional with the actual spatial ground state. Passing to the mean of a collapsing cluster can lose the desired vector. We bound the signed error on the original words and determine *exactly* when the bound collapses in an ordered limit. It captures every almost-maximizing direction left by the chosen exact symmetries. In particular it can work when the unprojected thermal weight of the vacuum tends to zero on each fixed torus. Sections 5 and 6 determine how many occurrences of a mark are sufficient and sometimes necessary to test collapse, allowing arbitrary empty lengths. The cost may include twisted seams. The conditions are not established along YM-D15.

At fixed volume index $k$ refine along the full mesh sequence $N$. Let $S\ge0$ be the physical one-step transfer, compact with simple largest eigenvalue $\lambda>0$ and unit eigenvector $\Omega$. Take the supplied temporal period $M$. Let $A$ denote the entire prescribed word of width $r<M$, including internal time gaps, reflection, products, renormalization and centering. The finite-dimensional argument also works for bounded slabs and trace-class positive integer transfer powers on a separable space. More generally require the traces, adjoints, products and cyclic changes below to exist as stated (in particular the padded operators are Hilbert-Schmidt). Use
$$
  m={\operatorname{Tr}(S^{M-r}A)\over\operatorname{Tr}S^M},\qquad
  g={\langle\Omega,A\Omega\rangle\over\lambda^r}.
$$
Treat real and imaginary parts separately by replacing $A$ by $(A+A^*)/2$ and $(A-A^*)/(2i)$. Thus $m,g$ in what follows are real. An adjoint reverses the *whole* slab.

Choose an orthogonal projection $P$ commuting with $S$ and fixing $\Omega$, possibly $I$. On its range form
$$
 D=PS^MP,\qquad
 B=PS^{(M-r)/2}(A-mS^r)S^{(M-r)/2}P,\qquad
 p=\|D\|=\lambda^M,\qquad Y=D/p,\quad X=B/p.                 \tag{1}
$$
In particular $\langle X\rangle_\Omega=g-m$ even if $A$ changes sectors. Only the full unprojected periodic $m$ occurs here. Substituting a projected mean without its offset would change the question. A common rescaling $S\mapsto cS$, $A\mapsto c^r A$ cancels.

**Implementation.** One can take $P$ to be the average over a finite group of slice symmetries. In a trace of a product of $D$ and $B$, combine the facing half margins across a cut. At every block, including an empty block, use the same width $r$ (empty mark $S^r$). The gaps between marks then have integer length $M-r$ even for odd $M-r$. A projector at each cut is a sum over symmetry identifications. Each term can equivalently be written by transporting the whole marks and putting the net symmetry on one seam. No symmetry of the mark itself is required. The number of terms can be large. These are auxiliary periodic measurements at multiples of $M$, with twists if used.

For example, on a translation-invariant periodic Wilson spatial lattice one can average over spatial translations. The positive leading vector is invariant since a symmetry maps it to a positive unit vector in the same one-dimensional space. Here one uses positivity of the Wilson kernel in configuration variables (positive local weights, integrated gauge projection), as well as positivity as a transfer operator. For a strictly positive integral kernel a leading real eigenvector can be taken positive by replacing it by its modulus in the Rayleigh quotient. A finite group of any other verified measure-preserving symmetries preserving the kernel works as well. No truncation to a presumed list of low levels is involved.

## 2. Finite certificates with no required separation

For a nonzero compact self-adjoint Hilbert-Schmidt $C$ and even $n\ge2$ put
$$
 u_n(C)=(\operatorname{Tr} C^n)^{1/n},\qquad
 l_n(C)=(\operatorname{Tr} C^{2n}/\operatorname{Tr} C^n)^{1/n}.
$$
Use zero for both when $C=0$. Then $l_n(C)\le\|C\|\le u_n(C)$, and both converge to the norm. Indeed the power at $2n$ is at most $\|C\|^n$ times the power at $n$, and the power at $n$ is between $\|C\|^n$ and $\|C\|^{n-2}\operatorname{Tr} C^2$.

For sign $\sigma=\pm1$, $h>0$, write $C=D+\sigma h B$. Enclose
$$
 F_\sigma(h)={\|Y+\sigma h X\|-1\over h},\qquad
 {l_n(C)/u_n(D)-1\over h}\ \le F_\sigma(h)\le\
 U_{\sigma,n}(h):={u_n(C)/l_n(D)-1\over h}.                    \tag{2}
$$
In particular $-U_{-,n}\le g-m\le U_{+,n}$, by the vacuum Rayleigh quotient. The two upper numbers need not both be positive. With exact traces, doubling $n$ until each bracket has width at most $h$ always stops, even for tiny $p/\operatorname{Tr}S^M$. Expanding the powers requires all ordered products, including terms with nonadjacent marks. A binomial formula for commuting matrices is generally invalid. With uncertain data use outward bounds in (2), requiring positive denominators. There is no claim of noise stability or of a uniform cost under mesh refinement.

For an independent picture of the obstruction, consider an unprojected two-mark estimate with even $M>2r$. In the transfer basis put
$$
 R_j=S^{v+j}(A-mS^r)S^{v-j}/\sqrt{\operatorname{Tr}S^M},\qquad v=(M/2-r)/2,\qquad |j|<v .
$$
The Gram entries use periodic cuts with integer gaps for integer shifts. For $L=(R_j+R_{-j})/2-R_0$ the least cost in squared Hilbert-Schmidt norm of $R_0+wL$ at coefficient budget $H\ge1$ is obtained by clipping $-\Re\langle R_0,L\rangle/\|L\|_2^2$ to $[(1-H)/2,(1+H)/2]$ (any feasible $w$ for $L=0$). This follows by expanding the quadratic and using $|1-w|+|w|\le H$. No such choice alters a diagonal entry. For thermal probabilities $(q,1-q)$, $q>1/2$, and width-zero values $(1,-1)$, one has for every choice
$$
 (1/q-1)\|R_0+wL\|_2^2=(1/q-1)4q(1-q)=(g-m)^2=4(1-q)^2 .
$$
This explains why shift cancellation alone fails even as $q\downarrow1/2$.

## 3. Exact limiting range

**Theorem.** Fix $k$ and suppose $\|X_N\|\le C_k<\infty$ eventually. This is testable by $u_n(B)/l_n(D)$, allowing a mesh-dependent degree. It is an insertion hypothesis. Define
$$
 b_\sigma(\eta,N)=
 \sup_{\|v\|=1,\ Pv=v,\ \langle Y_N\rangle_v\ge1-\eta}
      \sigma\langle X_N\rangle_v,\qquad
 d_\sigma=\lim_{\eta\downarrow0}\limsup_N b_\sigma(\eta,N).
$$
All operators in a mesh expression are at that mesh. For each $h$ take the certificates of (2) at the terminating degrees above. Then
$$
       d_\sigma=\lim_{h\downarrow0}\limsup_N U_{\sigma,n(N,h)}(h).      \tag{3}
$$
More precisely, the smallest closed interval containing the subsequential limits of the centered readings on unit vectors in the chosen sector with $\langle Y_N\rangle\to1$ is $[-d_-,d_+]$. This is an envelope for uncertain vacuum selection. The actual vacuum may converge even with a nontrivial envelope.

**Proof.** Write $C_*=C_k$. For $2hC_*<1$, the negative spectral branch has magnitude at most $hC_*$ and the positive top is at least $1-hC_*$. Thus the norm equals the largest Rayleigh value. Any maximizer has defect $1-\langle Y_N\rangle\le 2hC_*$. Testing all vectors with defect at most $h^2$ gives
$$
 b_\sigma(h^2,N)-h\le F_\sigma(h)\le b_\sigma(2hC_*,N).
$$
The zero-bound case is immediate. Taking upper limits proves (3). An alternating pair of scalar readings need not give any interior point. Consider the smallest closed interval containing all such subsequential limits. Its two endpoints are attained by diagonal choice of meshes at $\eta=1/j$ with readings approaching the corresponding upper limits. Every allowable sequence lies between the endpoints in the limit. If the actual vacuum reading converges, all intermediate values are attained too, by interpolating from each maximizing vector to the vacuum at that mesh. Choose the phase with nonnegative overlap and normalize their straight segment. Its defect is no larger than the original defect, since $I-Y_N$ kills the vacuum and the squared norm of the segment is at least the squared coefficient of the other vector. Continuity then gives all intermediate values. $\square$

**Robustness interpretation.** The interval is unchanged if the test directions are replaced by simple leading vectors of arbitrary compact positive contractions $\widetilde Y_N$ on the sector with top one and $\|\widetilde Y_N-Y_N\|\to0$, keeping $X_N$ fixed. One inclusion follows from the Rayleigh quotient. Conversely for an allowed unit $v$ with defect $\eta$, put $Q=|v\rangle\langle v|$ and
$$
 \widetilde Y= Q+(1-\delta)(I-Q)Y(I-Q),\qquad 0<\delta<1 .
$$
The top is simple and the norm change is at most $\eta+2\sqrt\eta+\delta$, since $\|(I-Y)v\|^2\le\eta$. Send $\delta$ to zero. This interpretation concerns abstract positive operators. Such perturbations need not be Wilson transfers or preserve positivity of kernels.

**Ordered E8 criterion.** For every required test, separately on the real and imaginary parts, impose the following for each sufficiently large $k$.

1. The boundedness hypothesis holds at that $k$. The endpoints computed by (3) coincide, $d_+(k)=-d_-(k)=e_k$.
2. The resulting signed numbers $e_k$ tend to zero as $k\to\infty$.

Then $\lim_N(g_{k,N}-m_{k,N})=e_k$ exists at each such $k$ and the required ordered difference vanishes. Indeed every accumulation point is in the singleton interval. The periodic readings themselves need mesh limits too if separate ground limits are desired. For agreement robust to **all** the above perturbations, meaning the same fixed-$k$ error limit for every choice, these conditions are also necessary under boundedness. Use the two attaining subsequences and the unperturbed vacuum on the remaining meshes. No exchange of the mesh and small-source limits is used. No claim about a product follows from testing only its factors.

If $r$ eventually consumes less than a fixed fraction of the period, the auxiliary powers can place all seams in empty time. For a fixed physical test one still needs control of its renormalized norm. A uniform bound on raw step operators alone need not control $B/p$. In the favorable case that $\|C\|_2/\|C\|$ and $\|D\|_2/\|D\|$ are bounded uniformly in the mesh at fixed $k,h$, the inequalities before (2) give uniform approximation by taking one fixed sufficiently large power at that $k,h$. Otherwise (3) may require increasing powers before mesh removal.

## 4. A symmetry test with a collapsing spectrum

Here is a positive-kernel model in which projecting the cuts makes a qualitative difference. For each $N\ge2$ put $d=N$, $M=N$, $u=d^{-1/2}(1,\dots,1)$, $P=|u\rangle\langle u|$ and
$$
 S=P+\exp(-1/N^2)(I-P).
$$
The matrix has strictly positive entries, simple top one, and commutes with cyclic translations. Their average is $P$. The unprojected vacuum weight is $[1+(N-1)\exp(-1/N)]^{-1}\to0$, and the entire spectrum of $S^M$ approaches one uniformly. Use the multiplication mark $J=|1\rangle\langle1|$ on a single coordinate. For this mark alone $m=g=1/d$. Without projecting, the unit coordinate vector gives a centered reading tending to one with defect tending to zero, and $u$ gives zero. With projecting, $X=0$ exactly. In particular $J$ need not preserve the projected sector.

For every fixed word containing at least one such mark or a translate, separated by any admissible empty powers, the ground reading has modulus at most $1/d$ by the two end overlaps with $u$ (for one mark this is the same computation). The periodic numerator has modulus at most one by rank and contraction. Thus the signed limit is zero on every fixed such product, also on reflected products. Empty words agree exactly. The same follows for finite linear combinations with bounded coefficients by the estimates. The projected sector has dimension one, so (3) recovers the actual limit for every one of these words with bounded $X$. This toy family may be used at every $k$. It gives no estimate on the size of the invariant sector on a Wilson torus.

Two controls delimit the claim.

* For the same $S$, on a group acting trivially, keep $P=I$ in (1) and choose the width-zero mark $|u\rangle\langle u|$. Its true error tends to one. An invariant multiplet alone does not remove the ambiguity. Also, using the cyclic projection and replacing $m$ by the projected mean would give zero in this example, an incorrect conclusion for the original question.
* Even a vanishing outer width does not guarantee inner limits. Take two levels with $S^M=\operatorname{diag}(1,1-1/N)$ and mark $(-1)^N\operatorname{diag}(1,-1)/k$. The error has two distinct mesh limits at each fixed $k$ although every centered reading is bounded by $2/k$.

## 5. How many occurrences of a mark does the robust test need?

A mark is one occurrence of the **whole** fixed slab or its adjoint. Multiplying several marks at the same position still counts every occurrence. Empty evolution and known symmetries are not charged in this count. A new observable that combines arbitrary powers at unit cost is not part of this data model.

Fix $k$ and retain the boundedness assumption of §3. Put
$$
 b(c)=\max\{d_+-c,d_-+c\}
$$
for a proposed real error $c$. This is the radius about $c$ of the smallest enclosing interval. For an integer $j\ge1$ compute
$$
 R_{Nj}={(\operatorname{Tr}D^{2j})^2\over\operatorname{Tr}D^{4j}},\qquad
 A_{Nj}(c)=
 \left({\operatorname{Tr}[D^{2j}(B-cD)D^{2j}]^{r}
             \over\operatorname{Tr}D^{(4j+1)r}}\right)^{1/r}.       \tag{4}
$$
Here the numerator means the trace of the $r$-th power. Use even $r=r(N,j)\ge2$ so that $R_{Nj}^{1/r}\le H$ for a common finite $H$ (eventually at each $j$). For example take twice the ceiling of $\max(1,\log R_{Nj})$. The number $R_{Nj}$ is known before choosing marked data.

**Theorem (marked order).** With this choice,
$$
 {b(c)\over H}\ \le\ \liminf_j\limsup_N A_{Nj}(c)
 \ \le\ \limsup_j\limsup_N A_{Nj}(c)\ \le\ H b(c).                 \tag{5}
$$
In particular the test for $b(c)=0$ needs only logarithmic marked order, and two marks suffice when $R_{Nj}$ stays bounded. A bound at $j=1$ suffices in the latter statement by the trace estimate in the proof below, even without using monotonicity of $R_{Nj}$. If $\limsup_j\limsup_N R_{Nj}^{1/r}=1$, the ordered value in (5) is exactly $b(c)$. The unmarked time lengths and the total time of the products in (4) are unrestricted. The result concerns exact data.

**Proof.** Write $F=X-cY$ and $L_j=Y^j F Y^j$. The limiting worst absolute reading of $F$ on the near-maximizers in §3 is $b(c)$, since replacing $cI$ by $cY$ costs at most $|c|\eta$ there. Let $b_N'(\eta)$ be the supremum of $|\langle F\rangle|$ at defect $\le\eta$, and let $\|F\|\le C$. Compress to $Y\ge 1-\eta$ for $0<\eta<1$. The compression of $F$ has norm at most $b_N'(\eta)$ by self-adjointness. Dropping the other rows and columns of $L_j$ costs at most $2C(1-\eta)^j$. In reverse a near-maximizer $v$ satisfies $\|(1-Y^j)v\|^2\le j\eta$ by spectral calculus. Consequently
$$
 b_N'(j^{-3})-2C/j\ \le\ \|L_j\|\ \le\ b_N'(\eta)+2C(1-\eta)^j.
$$
Take the mesh upper limit first, then let $j$ grow and finally let the fixed $\eta$ decrease to zero in the upper estimate. This proves $\lim_j\limsup_N\|L_j\|=b(c)$.

In (4) the unknown power of $p$ cancels exactly. Since $Y$ is a positive contraction with top one,
$$
 1\le\operatorname{Tr}Y^{2j}\le R_{Nj},\qquad
 1\le\|Y^{4j+1}\|_r\le R_{Nj}^{1/r}.
$$
Subscript $r$ denotes the Schatten norm. The singular values of $Y^j L_j Y^j$ are bounded by those of $Y^j$ times $\|L_j\|$ (approximate the left factor by matrices of lower rank). Hence
$$
 R_{Nj}^{-1/r}\|L_{2j}\|\ \le\ A_{Nj}(c)\ \le\
 (\operatorname{Tr} Y^{jr})^{1/r}\|L_j\|\ \le\ R_{Nj}^{1/r}\|L_j\|.
$$
Both uses of $R_{Nj}$ can also be replaced by the larger-than-needed $\operatorname{Tr}Y^2\le R_{N1}$ in this estimate. This proves (5). $\square$

The test does not require guessing the true ground reading as an input. With $r$ chosen independently of $c$, changing $c$ by $\Delta$ changes $A_{Nj}$ by at most $|\Delta|$, by the triangle inequality and the identical blank denominator. Thus the infimum over rational $c$ of the ordered upper test is zero exactly when the interval is a singleton. Indeed the minimum of $b(c)$ is half its width, and any rational sequence with upper test tending to zero must approach its unique center in the singleton case. The same $c$ must be used across meshes and blank lengths in each test.

## 6. Sharpness with all empty lengths available

For general positive transfers the logarithmic order for collapse in §5 cannot be replaced by a sublogarithmic bound. Even an arbitrarily large **fixed** multiple of the logarithm can fail to recover the *exact numerical radius* of a noncollapsed interval. This is a lower bound for identifying the robust envelope from the specified data, not for the actual vacuum error.

**Moment lists.** Let $l\ge2$, $v>0$, $J=\lceil16 l^2 e^v\rceil$, $x_*=\cosh(v/l)$, $d=lJ+1$. Start with $J$ copies of each $\cos\theta_i$ for $\theta_i=(i-1/2)\pi/l$, $1\le i\le l$, and one extra point 1. A second list has the same sums through degree $l$, with the extra point replaced by $x_*$ and the other angles moved by at most $1/(4l^2)$. This is the construction of [#9815, §4](https://github.com/DTitovAI/physics-commons-research/blob/7891eec979a0cfe8970d1b19baf6a55d798b8174/pc-141-ym-e3-local-transfer/proof.md) before its final affine map. Here $v$ can exceed $l$, so we give the verification.

For angle changes $u_i$ the equations are
$$
 \sum_i\sin(j\theta_i)u_i=
 {\cosh(jv/l)-1\over jJ}+
 \sum_i{\cos(j(\theta_i+u_i))-\cos(j\theta_i)+j u_i\sin(j\theta_i)\over j}
 \qquad(1\le j\le l).
$$
The sine rows are orthogonal with squared lengths $l/2$ except the last, of squared length $l$, by summing the cosine progressions. The inverse has absolute row sums at most two. In the stated sup ball the derivative row sums of the remainder are at most $lj/(4l^2)\le1/4$. The map after applying the inverse contracts by at most $1/2$ and its value at zero has norm at most $2e^v/J\le1/(8l^2)$. This proves existence. The Chebyshev polynomials span all polynomials through degree $l$. This proof uses no restriction on $v/l$.

**Transfers and data.** Apply $x\mapsto(2+x)/(2+x_*)$ to both lists and use their entries as a diagonal *multiplication mark* $A$ with $0\le A\le I$ in dimension $d$. On both use
$$
 P_0=|u\rangle\langle u|,\qquad u=d^{-1/2}(1,\ldots,1),\qquad
 S=P_0+\exp(-1/(dM))(I-P_0).
$$
Here $M$ can be any positive even mesh period and the selected sector is the whole space. The one-step matrices are strictly entrywise positive, symmetric, stochastic and positive definite. The marks have width zero. Every empty power is a linear combination of $I$ and $P_0$. Every cyclic product with at most $l$ occurrences of $A$ and arbitrary empty lengths has exactly the same trace for both lists. Indeed, terms without a $P_0$ give power sums, and cutting at each $P_0$ gives products of empirical moments. This applies even to all real nonnegative empty lengths and all adaptive choices of them. No identifying twists or other probes are supplied in this lower bound.

**Two different radii.** The actual error is zero on both sides since the periodic diagonal is uniform and the vacuum is $u$. Also $Y=S^M\to I$ in operator norm in the sense $\|Y-I\|\to0$. For fixed $j$, $R_{Nj}/d\to1$ along any sequence of the growing examples (take the list index as mesh index). We have
$$
 m=(2+1/d)/(2+x_*),\qquad \|X-(A-mI)\|\longrightarrow0 .
$$
Every unit vector has defect tending to zero. Thus the radius $b(0)$ is the limiting centered sup norm when this limit exists.

* Take $v/l\to\infty$ with $v\to\infty$. Then $\log d\sim v$ and the radii are zero and one. For the first list even $\|A\|$ tends to zero, while the second list contains a unit entry. All data through $l=o(\log d)$ agree. More generally, for any prescribed mark budget $f(d)=o(\log d)$, take integer $v\to\infty$ and $l\le v$ tending to infinity, with $l=o(v)$ but $l\ge f(d)$. This is possible by choosing $l$ at least $\sqrt v$ and at least the supremum of $f(n)$ over $e^v\le n\le e^{2v}$, rounded up. The constructed $d$ lies in that range for all large $v$. Thus a sublogarithmic mark budget cannot decide collapse in general.
* Take $l/v\to C_0\in(0,\infty)$ with $v\to\infty$. Then $\log d\sim v$ and $x_*\to x=\cosh(1/C_0)>1$. The radii are $1/(2+x)$ and $x/(2+x)$, respectively. Indeed each ordinary coordinate before the affine map lies in $[-1,1]$ and each list has its indicated extra point. Taking $C_0$ larger than any given fixed multiplier proves the second claim for budgets on the scale of $\log d$, even with unlimited time.

The mark budget in this obstruction is per trace, on the scale of the dimension or equivalently the initial effective rank. The lower bound already holds without twists, with arbitrary-time readings for one fixed type of mark. It is not an obstruction when additional spatially resolving measurements are free. Nor does it show failure of E8 on a Wilson family.

## 7. Position relative to existing tests

The raw comparison in [Yu and Qian, §9](https://github.com/OpenRSI-Foundation/physics-commons/issues/4762), the signed moment filter in [#6436](https://github.com/OpenRSI-Foundation/physics-commons/issues/6436) and [Sun, #7244, Theorem 4](https://github.com/OpenRSI-Foundation/physics-commons/issues/7244) address trace defects, signed errors and cluster averages. A cluster average can agree with the vacuum under additional equality assumptions. Here cuts can eliminate different representations even with unequal readings on the discarded levels, and the two slopes detect remaining ambiguity within the retained space. Unlike the shift construction in [#9844, §8](https://github.com/OpenRSI-Foundation/physics-commons/issues/9844), the argument uses higher ordered products and estimates the error on the original slab without changing representatives.

Symmetry projection, norm derivatives and the power method are standard. For shifted thermal boundaries see [Giusti and Meyer](https://arxiv.org/abs/1011.2727). For the basic maximizing-vector notion see [Stampfli, The norm of a derivation](https://doi.org/10.2140/pjm.1970.33.737). The [earlier three-dimensional test, #9815, §6](https://github.com/OpenRSI-Foundation/physics-commons/issues/9815) already uses two signs and relates a fixed-source margin to all near-vacuum directions. Here the main addition is the marked-order theorem and obstruction in §§5–6, together with an E8 application using projected seams, the original unprojected reference and an exact interpretation of both endpoints under perturbations. Verification on the generating hierarchy of the selected Wilson family, E8 and PC-141 remain open.
