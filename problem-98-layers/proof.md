# Ground-energy bounds and dimer stability across planar interfaces in the orthogonal-dimer stack

Denis Titov, independent researcher. Written partial result, 11 December 2026. AI-assisted mathematics for Physics Commons Problem 98.

At the physical couplings $g=0.63,\ h=0.09$, the ground energy per spin on every even periodic box with sides at least four lies in $[-0.382475,-0.375]J$. We also bound the energy of every state in terms of its exchange across specified planar interfaces. For a tiling by $3\times3$ squares of dimers and even stack height at least ten, the dimer product is the unique ground state when every interface has strength $0.4771$, every interior planar interaction is at $0.63$, and every vertical interaction is at $0.09$. In the homogeneous model, a competing state with total spin zero must have Schmidt number at least three across some layer versus the rest of the stack. Whether such a competitor of any spin exists at the target remains open. [Problem 98](https://openrsi.foundation/openrsi-physics/#task-frontier-ortho-dimer-3d)

## Model and exact three-layer identity

Set the strong exchange $J$ to one in the operators below. On dimer $i$, $T_i=S_{i,1}+S_{i,2}$ and $Q_i=T_i^2/2$. Write $D_z=\sum_{i\in z}Q_i$, $D=\sum_z D_z$, and $P_z=D_z+g B_z$. The in-plane sum $B_z$ contains one triangle $T_i\cdot S_{j,t}$ for each directed nearest-neighbour edge of the dimer-centre lattice. Each nearest-neighbour physical spin bond appears once. The vertical exchange on an interface is $V_{z,z+1}=\sum_i T_{i,z}\cdot T_{i,z+1}$, with $i$ here the fixed planar dimer anchor. The shifted physical Hamiltonian is $K=(H-E_D)/J=\sum_z P_z+h\sum_z V_{z,z+1}$, where $E_D=-3NJ/8$ for $N$ physical spins. The product of all dimer singlets has $D=K=0$, and $D$ is at least the identity on its orthogonal complement. [Model and comparison certificates](https://github.com/OpenRSI-Foundation/physics-commons/issues/264)

On a periodic stack of even height at least four, let
$$
 W_z=P_z+P_{z+1}+P_{z+2}+\tfrac32 h(V_{z,z+1}+V_{z+1,z+2}).
$$
Then $K=\tfrac13\sum_z W_z$. Every plane appears three times and every vertical interface twice. The coupling to test in this open window is $27/200$. The same identity holds when the in-plane interactions chosen in different layers vary. For a single vertical column in the window,
$$
 T_-\cdot T_0+T_0\cdot T_+\ \succeq\ -(Q_-+Q_0+Q_+).
 \tag{1}
$$
The exchanges preserve the three single-dimer occupations. If the middle is a singlet their sum vanishes. If it is a triplet, one occupied end has spin one and two occupied ends have total spin at most two. Coupling this total spin $s$ to the central triplet gives a lower bound $-(s+1)$ for $s\ge1$, and zero for $s=0$. This proves (1), with equality possible for two and for three occupied sites. Translating (1) gives $V\succeq-3D/2$ for the whole stack. The exact spin-one checks cover every nonempty occupation pattern. [Verification](verify_spins.py)

## Energy per spin at the homogeneous target

On **every periodic box with even physical sides at least four**, the claimed unconditional energy bound is
$$
 -\frac{15299}{40000}\ \le\ \frac{E_0}{NJ}\ \le\ -\frac38.
$$
The dimer product gives the upper endpoint. The earlier lower endpoint was $-153/400$. The most that any state can gain over the dimer product has thus decreased from $3J/400=0.0075J$ to $299J/40000=0.007475J$ per spin. This is a reduction of $1/300$ of the earlier uncertainty. [Previous bound and original twenty-spin fragment](https://github.com/OpenRSI-Foundation/physics-commons/issues/264)

Keep every local interaction and every zero-sum redistribution of that earlier fragment unchanged. Its translated average is the physical Hamiltonian shifted by the dimer energy. A constant $\tau$ in the local normalization adds $\tau/2$ per physical spin. We reduce the certified local offset from $3/200$ to $\tau=299/20000$. The input and the original Gram verifier are pinned by their SHA-256 digests. The physical Pauli identity, the omitted all-singlet columns and all sixteen symmetry blocks are checked. The blocks have total order 184,754. Each of the two largest has order 37,037.

For clarity, write $M(\tau)$ for an integer block with denominator $d$ in its unnormalized orthogonal basis. For the fourteen smaller blocks the Gram residual is certified directly at $\tau$. For the two largest, use a factor proposed at $\tau_p=933/62500$. The target matrix is $M(\tau_p)+d(\tau-\tau_p)W$, where $W$ is the diagonal matrix of positive basis norms squared. For grid $k$ and integer factor $L$, compute the diagonal entry minus the sum of the absolute off-diagonal entries in each row of $2^k M(\tau_p)-LL^\top$. If the smallest such margin is $m$, the final residual has margin at least
$$
 m+2^k d(\tau-\tau_p)\min W_{ii}.
$$
Here $k=20,\ d=102400000000,\ \min W_{ii}=2$ in both large blocks. The added margin is 4,724,464,025,600. The resulting certified positive margins are 3,257,288,624,302 and 7,622,251,881,131. Gershgorin's inequality proves positivity even when the smaller proposal by itself has a negative signed residual. The earlier all-singlet columns are annihilated by the unlifted operator, so they also pass at the positive target offset. A separate reconstruction directly at $\tau$, from the physical input, reproduced all sixteen target block hashes. All quantities deciding the claim are integers or rationals. [Reconstruction and Gram checks](verify_energy.py)

## An exact bound inside a ribbon or a square

Use dimer-centre coordinates $(u,v)=((x-y)/2,(x+y)/2)$ from the physical plaquette anchor $(x,y)$ with $x=y\bmod 2$. A dimer sends its two triangles along the $u$-axis if $u+v+z$ is even, and along $v$ otherwise. The two incoming arrows use opposite tips. The tips at each dimer can be labelled by the sign of the incoming arrow. Periods $L_x,L_y$ identify centre coordinates by $(L_x/2,L_x/2)$ and $(-L_y/2,L_y/2)$.

In each plane choose either a partition into parallel ribbons of two adjacent rows, or a tiling by disjoint $3\times3$ squares of dimer centres. Let $B_{\rm in}$ denote the triangles internal to the tiles, summed over all planes, and $C$ the remaining triangles. The constants below apply if all planes use ribbons, or if all use squares, respectively. Orientation and offset may vary by layer. Use partitions compatible with the physical periods and with injective local cells. In particular planar periods divisible by four and at least eight work for the ribbons, and periods divisible by six and at least six work for the squares. Both constructions hold at arbitrarily large sizes, for instance when both planar periods are divisible by twelve.

For $G=63/100$ we obtain the following operator inequalities on the full spin Hilbert space:
$$
 aD+G B_{\rm in}\succeq 0,\qquad
 a_{\rm ribbon}=851/1000,\qquad a_{\rm square}=81/100.
 \tag{2}
$$

**Ribbon.** Slide a $4\times2$ window by one centre at a time along each ribbon. The two parities of the start supply two local operators with rational coefficients. The file lists the eight coefficients of $Q_i$ followed by its directed triangle coefficients. The order is given in the verification program. For each row and orientation the onsite coefficients of all windows containing a specified dimer add to $a$. For each horizontal arc sign and each direction between rows the corresponding coefficients add to $G$. The test also builds strong dimers from physical plaquette corners and counts the actual spin tips on 24 tori, offsets, layer parities and orientations in combination. [Rational weights](ribbon_weights.json) · [Coefficient and matrix verifier](verify_ribbons.py)

Each window operator is invariant under joint spin rotation. Every spin multiplet of its sixteen half-spins has a zero-magnetization vector, so this sector suffices. The matrix uses $4S_i\cdot S_j=2\,\mathrm{Swap}_{ij}-I$ and $2Q_i=I+\mathrm{Swap}_{i,1;i,2}$. The tensor of dimer singlets is annihilated exactly. Add a positive multiple of its projector to test the orthogonal complement. Inversion of the rectangle (including reversal of its dimer tips) and global spin inversion split the sector into four blocks. The integer Gram residual is strictly diagonally dominant in each checked matrix after subtracting the proposed squared factor, with positive diagonal. Removing the singlet lift gives a positive semidefinite local operator. We tested both parities, eight blocks in all, with total dimension $2\binom{16}{8}=25740$. Summation gives (2) for an entire ribbon of arbitrary length.

**Square.** The unweighted operator on its nine dimers has nine onsite terms and twelve triangles. With integer weights 81 and 63 in units of $1/100$, its two reflections and spin inversion yield eight blocks of total dimension $\binom{18}{9}=48620$. The same exact Gram test establishes its sign. Transposing the square gives the second layer parity. The physical-coordinate check independently counts the internal bonds on three tori at all nine offsets and both layer parities. [Square matrix verifier](verify_square.py) · [Lattice and interpolation checks](audit.py)

Combining (2) with (1) proves that the open, strengthened three-layer window with its interfaces cut has energy at least $(1-a-27/200)\sum D_z$ in the three layers. The proof includes arbitrary entanglement among their spins. For one open $3\times3$ square in each of three aligned layers this covers all 54 physical spins. On a cut periodic stack we obtain
$$
 K_{\rm cut}=D+G B_{\rm in}+hV\succeq \Delta D,\qquad
 \Delta_{\rm ribbon}=7/500,\qquad \Delta_{\rm square}=11/200 .
 \tag{3}
$$
The dimer product is the unique ground state and the gap is at least $\Delta J$, independently of lattice size. Since $K=K_{\rm cut}+GC$, on the homogeneous physical problem a competitor of energy at most $E_D$, distinct from the dimer product, requires
$$
 \langle C\rangle\le-\frac{1}{45}\langle D\rangle
 \quad\text{for every such ribbon partition},\qquad
 \langle C\rangle\le-\frac{11}{126}\langle D\rangle
 \quad\text{for every such square tiling}.
 \tag{4}
$$
In particular any fully interacting trial confined to separated two-row ribbons (respectively separated squares), with intervening dimers fixed in singlets and no active planar edges between tiles, obeys (3) in expectation. All active dimers may be entangled, including across layers. More generally (4) tests the full state directly from its boundary exchange expectation.

## Restoring the interfaces

Replace the planar coupling on all the removed interfaces by one common number $s$. Every internal edge keeps planar strength $G$. Suppose $V\succeq-vD$. By rescaling (2), at $g_r=G(1-hv)/a$ the cut Hamiltonian is positive semidefinite. Our earlier homogeneous bound at $g_b=307879/500000=0.615758,\ h=0.09$ has gap coefficient $d_b=8954533/14270100000000>0$. Let
$$
 w=\frac{g_r-G}{g_r-g_b},\qquad s_* = w g_b .
$$
Then $0<w<1$. Weighting the homogeneous operator by $w$ and the cut operator at $g_r$ by $1-w$ gives interior coupling $G$, interface coupling $s_*$, full vertical coupling $h$, and a lower bound $w d_b D$. Interpolation with (3) proves uniqueness and a positive uniform gap for every common interface coupling in $[0,s_*]$. The inference uses linearity of the whole Hamiltonian and requires no assumption about the sign of an individual bond. [Homogeneous comparison](https://github.com/OpenRSI-Foundation/physics-commons/issues/277)

| Even stack height | $v$ | Ribbon interfaces through | Square interfaces through |
|---|---:|---:|---:|
| At least 4 | $3/2$ | 0.2593 | 0.4619 |
| At least 8 | $71/50$ | 0.3228 | 0.4757 |
| At least 10 | $1411/1000$ | 0.3285 | 0.4771 |

All entries are rounded down. The last two vertical constants use the seven-site and nine-site spin-one windows from the preceding local work. We replayed all 73 integer interval checks. At height at least ten the exact square endpoint is $13579619053/28462400000$. The homogeneous target would require $s=0.63$. One third of all planar triangles cross tile interfaces in this square tiling. In the two-row tiling, the fraction is one quarter. [Vertical certificate](../problem-98-seven/vertical.py) · [Exact interpolation](audit.py)

**Nonuniform interfaces for aligned squares.** Keep a single square tiling aligned through the entire stack. For each square column $A$ pick any $t_A\in[-1/3,1]$. The unique ground state and the endpoint gap lower bound $w d_b J$ also hold with the coupling
$$
 s_{AB}=s_*t_A t_B
$$
on the interface between adjacent square columns $A,B$. To see this, jointly rotate every physical spin in one square column by the same rotation. Each onsite, interior and vertical scalar exchange is preserved. Choose the rotations independently between columns, with mean rotation matrix $t_AI_3$ at $A$. Such a distribution exists throughout the claimed interval. The identity rotation has mean $I_3$. Equal mixing over the half turns about the three coordinate axes has mean $-I_3/3$. Convex mixing gives every intervening value. The mean of the rotated scalar exchange across the interface is exactly $t_A t_B$ times that exchange. Averaging the operator inequality at $s_*$ preserves its lower bound because $D$ is invariant.

In particular the square columns can be coloured in a checkerboard pattern on the specified periodic boxes. The two period translations change the square indices by $(L_x/6,L_x/6)$ and $(-L_y/6,L_y/6)$, so both preserve colour. Taking $t_A=1$ on one colour and a common $t_B$ on the other gives the full interval $[-s_*/3,s_*]$ for a uniform seam. At even height at least ten this includes both $s=-0.1590$ and $s=0.4771$. This corollary uses alignment of the partitions in the vertical direction. [Boundary colouring and rotation checks](audit.py)

## A layer-spin requirement in the homogeneous model

Let $S_z^0$ be the projector onto **total** spin zero of the entire plane $z$, distinct from an individual dimer singlet. Define
$$
 X=\sum_z D_z(1-S_z^0).
$$
The factors commute since every $Q_i$ commutes with spin rotations on its plane. At $G=0.63,\ h=0.09$, on every periodic box with even sides at least four, we find
$$
 K \succeq \left(\frac{8849}{796475}-\frac{3h}{50}\right)D-12hX .
 \tag{5}
$$
Hence every state distinct from the dimer product and of energy at most $E_D$ satisfies
$$
 \frac{\langle X\rangle}{\langle D\rangle}\ \ge\
 \frac{909607}{172038600}=0.0052872262\ldots .
 \tag{6}
$$
This fraction weights planes by their triplet content. It is a strictly positive constraint even when the state has unbounded entanglement within each plane.

For a proof of (5), take one marked vertical column in three layers and number the sites $j=1,2,3$. Put $b=(3/500,6/125,3/500)$, $t=(3/10,57/5,3/10)$, and $C_j=1-S_j^0$ for the whole corresponding plane. The finite angular momentum inequality is
$$
 \tfrac12(T_1\cdot T_2+T_2\cdot T_3)+
 \sum_{j=1}^3 Q_j(b_j+t_j C_j)\succeq0.
 \tag{7}
$$
Within this one test the marked dimer occupation and the squared total spin of the rest of each plane commute with the operator. An empty dimer drops out. For an occupied dimer, layer spin zero is possible only when the rest has spin one. In that sector $C_j=I-|s\rangle\langle s|$ on the two spin-one factors. Every spectator multiplicity carries the same matrix. In every other rest-spin sector, $C_j=I$. Tensoring with a dummy spin one and replacing this identity by $I-|s\rangle\langle s|$ decreases the operator as $t_j\ge0$. Thus the same finite test suffices for all rest spins, including arbitrary entanglement with the rest of the stack.

Spin-one dot products have integer entries in the standard magnetic basis. The projector $|s\rangle\langle s|$ has coefficients $0,\pm1/3$. For each of the seven nonempty occupation masks we clear all denominators and compute the exact coefficients of $\det(xI+M)$ in the zero-magnetization sector. They are nonnegative and the constant is positive. Since $M$ is real symmetric, a negative eigenvalue would give a positive root. Integer spin ensures every multiplet meets this magnetic sector. The all-empty mask gives the zero operator. Summing (7) over all centres and columns gives $V+(3/50)D+12X\succeq0$. The earlier isolated-layer bound $\sum P_z\succeq(8849/796475)D$ gives (5). A two-layer test with the same logic yielded a weaker fraction, below $0.28\%$. The three-layer constant in (6) exceeds $0.52\%$. [Exact finite matrices](verify_spins.py) · [Isolated-layer bound](https://github.com/OpenRSI-Foundation/physics-commons/issues/264)

**Entanglement corollary.** If a competing state is supported on the total-spin-zero subspace of the entire stack, then across at least one layer versus the rest its Schmidt number is at least three. In a pure global singlet, the reduced density on a plane commutes with every spin rotation. Each spin-$s$ sector with positive weight therefore contributes at least $2s+1$ to its rank. Equation (6) implies positive weight for an integer spin $s\ge1$ on some layer. For a mixed global singlet, all pure states in any decomposition lie in the singlet subspace. If the Schmidt number across that cut were at most two, every member of an attaining decomposition would have zero weight on $s\ge1$, contrary to (6). A conclusion about entanglement across layers requires the stated global singlet hypothesis. The observable bound (6) holds for all states.

For a global singlet state invariant under the screw translation $(x,y,z)\mapsto(x+1,y+1,z+1)$, the same conclusion holds across **each** single-layer cut. The traces of $D_z$ and $D_z(1-S_z^0)$ in that state are independent of $z$, so (6) holds separately for each plane with positive mean triplet count. Averaging a putative global-singlet competitor over this symmetry preserves its energy and mean triplet count.

## Attempt to find a competitor in a three-layer window

We tiled the physical sites by $2\times2$ empty plaquettes and used a tensor product over these tiles, with an arbitrary total-spin singlet on each twelve-spin stack of three plaquettes. This permits entanglement among all three layers within a tile. Every strong dimer crosses tiles, so its mean triplet weight is $3/4$. All inter-tile spin exchanges have zero mean. Keeping every physical intra-tile exchange gives a twelve-spin scalar Hamiltonian with a constant $9/2$ per tile. Using $27/200$ on its vertical bonds, the lowest excess energy in this trial class, per dimer in units of $J$, lies in $[0.1126,0.1127]$. The lower endpoint comes from an exact Gram check on the zero-magnetization sector. Applying an integer polynomial in the Hamiltonian to a product of singlets supplies the upper endpoint by the variational principle. The uncoupled product of the in-plane plaquette ground states gives $0.12$. The interval concerns this trial class alone. [Geometry, integer witness and upper bound](verify_trial.py)

A second control uses triplets polarized alternately on the dimer-centre checkerboard and on adjacent layers. It has $D$ equal to the number of dimers, every planar triangle contributes $-1/2$, and every vertical link contributes $-1$. Its shifted energy is $7\langle D\rangle/25>0$. It already meets both sign requirements in (4). Geometry alone cannot make all omitted interface terms harmless. A proof for the homogeneous target must control their energy together with the positive interior terms, or use another unrestricted argument.

## A limit on separating the three layers from the vertical columns

Consider a proposed decomposition of $W_z$ into positive operators. Suppose each term acts either in one horizontal layer or in a single vertical column of three dimers. On arbitrarily large square tori this cannot work at $G=0.63,\ h=0.09$. The obstruction already occurs when the common planar strength exceeds a rational $c_3$ in
$$
 0.604880238382 < c_3 < 0.604880238383 .
$$
The earlier obstruction at about $0.611886$ concerned the entire periodic stack. Here the endpoints of the three-layer window are open and its two vertical bonds have the enhanced strength $3h/2$. [Original planar tensor and periodic-stack obstruction](https://github.com/OpenRSI-Foundation/physics-commons/issues/239)

On planes with both sides equal to a multiple of 24, take the spin-rotation-averaged planar densities of the earlier construction. All their single-dimer marginals are $(1-p)|s\rangle\langle s|+pI_t/3$. If $v$ is the average unweighted planar exchange per dimer, $v<0$, and the exact contraction gives $0.699283512581<p/(-v)<0.699283512582$. On a column put all three dimers in singlets with probability $1-p$. With probability $p$, use the normalized projector onto the multiplet of three spin-one dimers with end-pair spin two and total spin one. Its exchange sum is $(2-6-2)/2=-3$, and its three single-dimer marginals are $I_t/3$. The column and plane assignments thus agree on their intersections. Expanding operators in a tensor basis with identity and traceless single-dimer factors defines one linear functional on the sum of their operator spaces. It is nonnegative on every positive term of the proposed supports.

Its value on the window per dimer, averaged over the three layers, is $p+gv-3hp/2=(-v)(c_3-g)$, where $c_3=(1-3h/2)p/(-v)$. A negative value contradicts such a decomposition. The local densities need not be marginals of a physical state on the window, so this argument tests the proof method. It gives no variational state below $E_D$. [Recontract the planar tensor and check the open column](verify_obstruction.py)

With interfaces, average a putative family of such decompositions over every tiling offset, and over both orientations for ribbons. Each planar edge then occurs on a seam with frequency $f=1/3$ for squares or $1/4$ for ribbons. The average would give a separated certificate at the homogeneous coupling $(1-f)G+fs$. Thus the method cannot cover all placements with square seams above $0.554640715149$, or ribbon seams above $0.529520953532$. To prove window positivity at full strength by a local positive decomposition, at least one term must simultaneously span more than one layer and more than one column.

## Relation to the preceding work

The companion entanglement analysis proved that a state competing at the target must have entanglement depth at least seven dimers in some layer when all even periods are at least eight. That witness tests a factorization property of planar marginals. Equations (4) and (6) constrain the omitted planar exchange and the spin sectors of whole layers. The new ribbon proof allows arbitrary entanglement along an entire ribbon. The published $4\times4$-periodic tube uses horizontal wrapping and has full coupling on its wrapped interfaces. The published unrestricted stability interval reaches $g=0.615758$ at $h=0.09$. [Seven-dimer theorem and verifier](../problem-98-seven/proof.md) · [Periodic tube](https://github.com/OpenRSI-Foundation/physics-commons/issues/257) · [Unrestricted interval](https://github.com/OpenRSI-Foundation/physics-commons/issues/277)

Orthogonal-dimer chains, sufficient conditions in three dimensions and tensor-network studies of the weakly coupled layers have a substantial literature. The results above concern a specified centre-coordinate cut, a specified interpolation and a layer-spin witness in the registered model. We make no claim of priority for strip decompositions, projector methods or energy witnesses. [Koga, Okunishi and Kawakami](https://arxiv.org/abs/cond-mat/0003437) · [Chen and Büttner](https://arxiv.org/abs/cond-mat/0201003) · [Vlaar and Corboz](https://arxiv.org/abs/2302.07894)

Earlier work in Physics Commons by ryanmirjalili09-dot provided a local sum-of-squares certificate at a fixed planar coupling and the same $h=0.09$. The energy fragment and the homogeneous interpolation used here build on subsequent certificates linked above. [Earlier community certificate, issue 95](https://github.com/OpenRSI-Foundation/physics-commons/issues/95)

## Reproducing the checks

Use Python 3.12 with NumPy, SciPy, SymPy and python-flint, with assertions enabled. Run the following from the directory containing this proof. The Gram routines use floating arithmetic to propose factors. Integer products and integer residual margins establish the signs. Some recorded margins depend on the proposed factors. The rational endpoints and the proved inequalities can be checked across installations. The portable snapshot records the coefficients, block dimensions and verification outputs. [Verification record](checks.json)

```sh
python -B verify_ribbons.py
python -B verify_square.py
python -B audit.py
python -B verify_spins.py
python -B verify_trial.py
python -B verify_obstruction.py
python -B verify_energy.py /tmp/pc98-ground-energy.json
python -B verify_energy.py /tmp/pc98-ground-assembly.json --check-assembly /tmp/pc98-ground-energy.json
```

The scripts locate the previously archived verification programs by their original subdirectory names or by the dated directories in the working copy. In this working copy the independent layer replay is `python -B ../problem-98-correlations/replay.py /tmp/pc98-plane --only plane`. The seven- and nine-site vertical inequalities can be replayed from the adjacent `problem-98-seven` directory with `python -B -c 'from vertical import verify_vertical; print(verify_vertical())'`. All results in the verification record are local mathematical checks of this submission.
