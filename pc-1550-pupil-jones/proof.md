# A pupil Jones operator with a sharp three-component focal action

## Question and result

[PC-1550](https://openrsi.foundation/openrsi-physics/commons/p/PC-001550/) asks for a declared class of monochromatic beams, physical mode maps, polarizers and retarders, longitudinal control, the collimated limit and an independent-input demonstration. Here the class is the whole forward circular aperture in a homogeneous isotropic lossless medium. We give an ideal linear-optics construction and a numerical Maxwell-field demonstration. We do not assume that a uniform thin plate can implement a nonlocal operation.

The following distinction matters. A single three-by-three matrix valid at **every point** for **every beam** in this class has to be scalar. At **one designated focus**, every matrix allowed by a particular power metric can be implemented while specifying the whole outgoing field. This second assertion holds even with a restriction on which rays may mix. Two radii and three azimuths per radius suffice in each group. If different radii cannot mix, the class of possible transformations shrinks. A second design on a specified twelve-patch pupil needs only rigid relays and one constant scalar interferometer, with no variable radial remapping.

The power metric and its bright-coordinate dilation on finite ports are due here to [Qian, #2995](https://github.com/OpenRSI-Foundation/physics-commons/issues/2995). The new step is a continuum routing that makes the *same* optimal metric hold within every group. Merely replacing a sum by an integral in the finite-port construction would require separating global pupil functions. Our implementation does not require such a sorter.

## 1. Power ports and what the element does

Fix a wavenumber $k>0$, impedance $Z>0$, time convention $e^{-i\omega t}$ and $0<c<1$. Write
$$
 n=(\sqrt{1-t^2}\cos\phi,\sqrt{1-t^2}\sin\phi,t),\qquad c\le t\le1,\quad
 d\nu=dt\,d\phi/A,\quad A=2\pi(1-c).
$$
The numerical aperture relative to the refractive index is $\sqrt{1-c^2}$. All square-integrable complex vector amplitudes $a$ with $n^T a(n)=0$ a.e. are inputs. Let $P_n=I-nn^T$. The fields, with position measured from the focus, are
$$
 E(r)=\int a(n)e^{ikn\cdot r}d\nu,\qquad
 H(r)=Z^{-1}\int n\times a(n)e^{ikn\cdot r}d\nu .
$$
Each wave solves source-free Maxwell and these integrals and their derivatives converge. Translation of a focus just conjugates by pupil phases. With $q=n_\perp$ one has $d^2q=t\,dt\,d\phi$ in absolute value. The transverse Fourier amplitudes have the factor $1/(At)$ and the normal time-averaged Poynting product contributes $t/(2Z)$. Thus integrated forward flux by plane Parseval is $(2\pi/k)^2/(2ZA)$ times $\|a\|^2=\int|a|^2d\nu$. We use this last norm squared as power at the fixed aperture. In an ordinary pupil using $d^2q$ include the square-root change of measure. Flux is measured on entire planes.

A Jones operator here is a linear map on these transverse amplitudes. Devices compose by operator multiplication. An analyzer with spare loss ports gives a contraction. Reversible lossless transmission on all ports is unitary. A retarder gives phases on orthogonal channels, and a repeatable passive polarizer is an orthogonal projection (a contractive idempotent has orthogonal range and kernel by testing $x+\lambda y$ for range $x$, kernel $y$). The model allows lossless coordinate relays with their power Jacobians, changes of transverse frame, image interferometers and pupil masks. The construction below specifies their functions. It is monochromatic and treats these components ideally.

For any measurable routing into disjoint finite groups with normalized conditional weights $w_i>0$, $\sum_i w_i=1$, choose real orthonormal transverse frames $B_i$ and form a port column with blocks $b_i=\sqrt{w_i} B_i^T a(n_i)$. Apply a measurable matrix $C$ to this column at each group and set
$$
 a'(n_i)=B_i(Cb)_i/\sqrt{w_i}.
$$
Integrating $a'$ gives the **entire** transmitted field, with the magnetic field as above. Within this architecture all passive maps are precisely the fiber contractions. Necessity follows by localizing a test input on any positive-measure violating set, using a countable dense set of directions for the test. Unitarity or orthogonal projection holds exactly when it holds fiberwise. The same formula covers a direction-local Jones plate (one ray). Finite contractions are realizable using two unitary meshes and diagonal coupling into spare paths by singular value decomposition. Each unitary reduces to phases by successive two-port Givens eliminations. Parameters can be selected measurably, for example by orthogonalizing projections of coordinate vectors in a fixed order on each spectral multiplicity stratum. In particular the matrices in Sections 3 and 4 give explicit port actions.

**Obstruction.** If $E'(r)=J E(r)$ throughout an open spatial region for every input with a fixed matrix $J$, analyticity gives the identity everywhere. Uniqueness of the Fourier transform of finite measures then gives $a'=Ja$ a.e. Testing $P_ne_i$ shows $n^TJ P_n=0$ on the whole open cap by continuity. Thus $J^T n$ is parallel to $n$ on an open cone. The quadratic cross-product identity extends to every real vector by polynomiality, so testing basis vectors and their sums gives $J$ scalar. A directional device with $E'(0)=JE(0)$ on every input faces the same obstruction by localization. Nonlocal routing is essential.

## 2. The focal metric

Let $Fa=E(0)$, so $F^*u=P_nu$. Set
$$
 m=(1+c+c^2)/3,\quad g=(1+m)/2,\quad h=1-m,\qquad
 G=FF^*=\operatorname{diag}(g,g,h).
$$
The adjoint uses normalized pupil measure. The least power for field $v$ is $v^*G^{-1}v$, realized by $F^*G^{-1}v$ and proved by orthogonal projection off $\ker F$. Therefore every passive $T$ with $FT=JF$ satisfies
$$
 J^*G^{-1}J\preceq G^{-1},\quad\text{or equivalently}\quad
 D=G^{-1/2}JG^{1/2},\quad D^*D\preceq I .
$$
For unitary $T$, $JGJ^*=G$ by taking the product of $FT$ with its adjoint. A repeatable polarizer implies $J^2=J$ by surjectivity, hence $D$ is an orthogonal projection. These necessary conditions are sufficient even with the routing below. Thus all phase choices on a $G^{-1}$-orthonormal basis give the possible lossless focal retarders. The focal polarizers are precisely the metric-orthogonal projections.

## 3. Two radii attain the global bound

One latitude at $t$, sampled at three azimuths separated by $2\pi/3$, has average projector
$$
 D_t=\operatorname{diag}((1+t^2)/2,(1+t^2)/2,1-t^2).
$$
This follows by summing the first and second angular harmonics. It is also the full-ring average. If a device preserves each latitude but can mix arbitrary azimuths there, localization forces $J D_t J^*\preceq D_t$ a.e. for a passive device, equality for a unitary. Conversely these conditions suffice using the triples separately by the construction below with three rays. In particular taking $t\uparrow1$ rules out a nonzero transverse-to-axial entry of a fixed $J$ even with loss. For unitary transmission the two diagonal projectors onto the transverse plane and axial line must separately be preserved by congruence, since the coefficients vary independently. Only a transverse unitary and axial phase remain.

Instead pair $c<t<\sqrt m$ with the radius at
$$
 u=\frac{\sqrt{12m-3t^2}-t}{2},\qquad
 j=-\frac{du}{dt}=\frac{2t+u}{2u+t}.
$$
Indeed $t^2+tu+u^2=3m$, so $u(c)=1$, $u(\sqrt m)=\sqrt m$, and $u$ sweeps the other interval exactly once. Differentiation of $u^3-3mu=t^3-3mt$ gives
$$
 (t^2+j u^2)/(1+j)=m.
$$
For $0\le\phi<2\pi/3$, group the three rotated rays at each of $t,u$ with weights $1/[3(1+j)]$ on the first triple and $j/[3(1+j)]$ on the second. The outer measure is $3(1+j)dt\,d\phi/A$. Multiplication by the corresponding weights recovers exactly $d\nu$ for both triples. Seams and the axis have measure zero. The crucial identity is
$$
 M=[\sqrt{w_i}B_i]_{i=1}^6,\qquad MM^*=\sum_i w_iP_{n_i}
 =\frac{D_t+jD_u}{1+j}=G .
$$
There are twelve polarization ports. Put $W=M^*G^{-1/2}$ and choose
$$
 C=W D W^*+I-WW^* .
$$
$W^*W=I$, so $C$ acts as $D$ on the three bright coordinates and as identity on their orthogonal complement. It preserves the required contraction, unitary or projection property. Since $MC=JM$, integration gives $FT=JF$ for every pupil field. Changing the dark block to zero is another option for a polarizer. More generally the bright output is forced to be $D$ times the bright input with zero dark-to-bright block, by the identity on inputs supported in each group. The displayed choice fixes the remaining freedom.

The optical prescription cuts each of the two annuli into three sectors. Relay the sectors onto the common coordinates $(t,\phi)$ by the specified azimuth rotations and the single radial reversal $u(t)$, resolve two transverse polarizations per sector, apply the twelve-port mask $C(t,\phi)$, and undo the relays. The weights above are the power factors in that operation. One explicit polarizer passes the focal $z$ direction by taking $D=e_z e_z^*$. A retarder swaps $x,z$ in normalized coordinates with phase $\pi$ on $(e_x-e_z)/\sqrt 2$, leaving $y$ fixed. Both use the same relays. Piecewise constant approximations of the masks on compact pieces away from seams converge for each pupil by boundedness and dominated convergence. Omitting a set of measure $\eta$ costs at most $2\sqrt{\eta}$ in normalized field at any point for unit input if the changed groups have that total measure. This last bound uses Cauchy–Schwarz and groupwise contractivity. It is not an operator-norm estimate for a misregistered relay.

## 4. An alternative with one fixed interferometer and rigid relays

Here is a continuous high-aperture mode class requiring no radial warp and no spatially varying Jones mask. Take an open spherical patch $B$ about $(4,5,6)/\sqrt{77}$ small enough that all coordinates exceed $2/5$ and remain in disjoint intervals. For instance use a chordal radius $1/50$. For each of the three cyclic permutation matrices $R$ and four sign choices take
$$
 O_i=\operatorname{diag}(\pm1,\pm1,1)R .
$$
The twelve images $O_i B$ are pairwise disjoint and forward. Use normalized solid angle on their union. Sort the patches and bring their directions and electric vectors back by $O_i^T$. Reflections transform magnetic vectors as axial vectors, so the pulled-back waves are Maxwell waves. Assume ideal rigid image relays with matched optical paths and polarization-independent beam splitters. A reflection of the electric vector with a common minus sign can be compensated by a path phase.

For a column of scalar path amplitudes define $Lx=\frac12\sum_i x_i O_i$, with Frobenius metric on the nine matrix entries. $LL^*=I_9$ exactly. For each cyclic permutation its three entries have signs $(\pm1,\pm1,1)$, mutually orthogonal as functions of the four choices. The three permutations have disjoint supports covering all entries. Write $\mathcal J(X)=JX$. Program the **constant** scalar path matrix
$$
 C_0=L^*\mathcal J L+I_{12}-L^*L .
$$
It acts identically on both polarizations in the common direction. Since $LC_0=\mathcal J L$, the sum of the twelve physical electric vectors after returning the paths equals $J$ times their original sum for each base direction. To see this, apply the matrix identity to the path coefficients of each of two common transverse vectors and then multiply by that vector. The complete transmitted pupil is
$$
 a'(O_i n)=O_i\sum_j (C_0)_{ij} O_j^T a(O_j n),\qquad n\in B.
$$
This also directly proves transversality. The mean of the twelve $O_i nn^T O_i^T$ is $I/3$ for each $n$, so the global focal metric is $G=2I/3$. Every ordinary three-component contraction is allowed by this metric and the formula realizes all of them. In particular, the retarder swapping $x,z$ and the analyzer passing $z$ require only constant couplers, phase shifters and, for loss, dump outputs between the relays. The same circuit works for arbitrary, mutually unrelated spectra on the twelve patches. It is not a preparation specialized to one illumination.

## 5. Independent inputs and collimation

For the full cap let $e_i$ be a Cartesian unit vector. Use unit-power pupil inputs
$$
 a_i(n)=P_n e_i/\sqrt{G_{ii}} .
$$
They are mutually orthogonal in the power norm. With $D$ swapping $x,z$ and fixing $y$, Section 3 sends $a_x$ to $a_z$ and $a_y$ to $a_y$ **as full functions**, since their port columns are $We_i$. Thus the two independent focal outputs are $\sqrt h\,e_z$ and $\sqrt g\,e_y$. At $c=1/2$ these squared fields are $5/12$ and $19/24$. The first saturates the longitudinal bound from Cauchy–Schwarz. The axial analyzer deletes the $a_y$ input and passes $a_z$. Section 4 has the same test with $g=h=2/3$ by its path formula. In that formula the path coefficients of $a_i$ in a common real transverse vector $b$ are proportional to $L^*(e_i b^T)$.

For another pair of inputs use the continuous meridional rotation frame
$$
 B(n)=\begin{bmatrix} I_2-qq^T/(1+t)\\ -q^T\end{bmatrix}.
$$
It has $B^TB=I$ and $B^Tn=0$. Uniform entrance polarizations $B(n)e_1,B(n)e_2$ give focal fields $\ell e_x,\ell e_y$, $\ell=(3+c)/4$, by azimuthal integration. Under the same retarder the focal fields become $\ell\sqrt{h/g}\,e_z,\ell e_y$. This test includes components outside the bright subspace. [The numerical demonstration](check.py) propagates both pairs and reconstructs the first pair off axis with a second integration rule.

As $c\uparrow1$, $B$ tends uniformly to the inclusion of the transverse plane. The local plate $a'=B D_2 B^T a$ implements any ordinary two-component contraction $D_2$ in the moving frame and recovers its laboratory Jones action on collimated beams. The laboratory longitudinal component is bounded in pupil norm by $\sqrt{1-c^2}\|a\|$. For the focal architecture with $D=D_2\oplus1$, the transverse focal action is exactly $D_2$ already. On uniform entrance polarizations the output converges in normalized pupil norm to the usual collimated result since $a_x,a_y$ converge uniformly to constant polarizations and the device is contractive. For an axial exchange $h\to0$, and the physical focal axial amplitude at unit normalized power vanishes. There is no extra longitudinal free-space polarization.

## 6. Scope and precedents

The [structured-waves roadmap, §3](https://doi.org/10.1088/2040-8986/acea92) discusses three-dimensional polarization and the missing element calculus. [Alonso](https://arxiv.org/abs/2008.02720) describes the local geometry. [Urbach and Pereira](https://arxiv.org/abs/0812.3506) optimize focused electric components at fixed power. Neither preparing a prescribed focal vector nor its maximum amplitude is claimed as new. The finite-port metric argument and the exchange example follow [#2995](https://github.com/OpenRSI-Foundation/physics-commons/issues/2995). Programmable port interferometers are standard, see [Clements et al.](https://arxiv.org/abs/1603.08788). The two-radius construction, its one-radius obstruction and the constant scalar twelve-patch implementation address the continuous mode-map problem. All conclusions concern ideal components in the stated architecture, without a laboratory claim or a claim about every material implementation.
