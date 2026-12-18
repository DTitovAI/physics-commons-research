# CHSH activation for every entangled input with a single-copy Bell-local auxiliary

Denis Titov · Independent researcher · PC-11163

## Statement

Let $\tau$ be a finite-dimensional state of $N\ge2$ parties, outside the convex hull of products over the parties. Fix any pair, labelled 1 and 2. There exists a finite-dimensional state $\sigma$ shared among the same parties with all three properties below.

1. One shared-randomness model works for ordinary single-copy Bell experiments on $\sigma$ with arbitrary local POVMs. The distribution of the hidden variable is independent of the measurement menus. It can have finite support.
2. On $\sigma$ alone no successful local filtering, even involving the other parties, can yield a CHSH violation on the designated pair.
3. On $\tau\otimes\sigma$ local filters have a joint success event of strictly positive probability on which the designated pair violates CHSH. Success is determined before the measurement settings are chosen.

The answer to [PC-11163](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11163) is therefore affirmative. An auxiliary of local dimensions at most $2\dim\mathcal H_i+1$ suffices for input spaces $\mathcal H_i$. One party can omit the extra dimension.

## 1. The prior theorem and the margin

Write $\mathcal C_{12}$ for states satisfying property 2. We invoke [Liang, Masanes and Rosset, Theorem 3 and Eqs. (7)–(10)](https://arxiv.org/abs/1210.0548) (LMR). Their theorem supplies $\rho\in\mathcal C_{12}$ with $\tau\otimes\rho\notin\mathcal C_{12}$. It applies to every non-fully-separable input, after any permutation fixing the desired roles. Their proof allows local seed spaces $K_i=\mathcal H_i'\otimes\mathbb C^2$, $\mathcal H_i'\simeq\mathcal H_i$. Put $d_i=\dim K_i$. No claim of ordinary all-POVM locality for this seed is required.

Fix a successful product filtering map $\mathcal F$ on the joint system, followed by tracing unused systems, and signs and settings of a CHSH operator $B$ giving a violation. A sum of product branches violating a linear CHSH bound has at least one violating product branch. Single Kraus operators may be scaled down to contractions, preserving the strict conditional violation. For a seed state $\omega$ define

$$g(\omega)=\operatorname{tr}[(B-2I)\mathcal F(\tau\otimes\omega)],\qquad g=g(\rho)>0.$$

This is linear on subnormalized inputs. For normalized states, $-6\le g(\omega)\le 2$ by the algebraic CHSH range and trace nonincrease. In particular, $g$ includes the probability of the joint filtering event.

Take $S$ to be all parties except one, $k=|S|$, and put

$$D_p(X)=pX+(1-p)\operatorname{tr}(X)I_d/d,\qquad p=1-g/(16k).$$

Apply $D_p$ at each site in $S$ and the identity elsewhere to obtain $\rho_p$. The term leaving every site intact has weight $p^k\ge1-g/16$. This gives

$$g(\rho_p)\ge (g+6)p^k-6\ge g/2>0. \tag{1}$$

A strictly positive margin therefore survives an explicit amount of local noise. Also $\mathcal C_{12}$ is closed under local channels. Any subsequent successful branch can be composed with those channels, giving a permitted preprocessing on the original seed. This argument applies to filters with additional outcomes by resolving the branches and summing the unnormalized CHSH bounds.

## 2. A local channel with a common parent for all measurements

At dimension $d\ge2$, add an orthogonal flag $|\perp\rangle$. Consider the channel

$$T(X)=\eta D_p(X)\oplus(1-\eta)\operatorname{tr}(X)|\perp\rangle\langle\perp|.$$

For each $p<q<1$ we can take

$$\eta=dq(1-q)^{d-1}. \tag{2}$$

A smaller positive value follows by independent thinning. We will prove that **one finite parent POVM** on $\mathbb C^d$ simulates the pullbacks $T^*(M)$ of *all* POVMs on the enlarged space. A parent means a fixed measurement followed by a classical response that can depend on the entire requested POVM.

For the activation conclusion alone one could use [Sekatski, Giraud, Uola and Brunner, Result 2](https://arxiv.org/abs/2304.03888) with efficiency $(1-p)^{d-1}$ and their continuous parent. We give the finite construction and an efficiency comparison below.

### A finite set of directions

Set $r=p/q<1$. Choose a finite list of rank-one projectors $P_j$ such that all $D_r(\xi)$ for states $\xi$ belong to their convex hull. Here are details to ensure uniformity over future inputs.

Take a Euclidean $\delta$-net of unit vectors in $\mathbb C^d$, with $\delta^2\le(1-r)/d$, and use their projectors. A maximal separated set suffices and the disjoint radius-$\delta/2$ ball bound gives at most $(1+2/\delta)^{2d}$ points. For any Hermitian test matrix subtract its mean eigenvalue, leaving a traceless matrix $H$ with largest eigenvalue $L\ge0$ and smallest eigenvalue at least $-(d-1)L$. A net point within $\delta$ of a top eigenvector has squared overlap at least $1-\delta^2$. Its expectation is at least $L-dL\delta^2\ge rL$. Meanwhile $\operatorname{tr} H D_r(\xi)\le rL$. Separation in the trace-one affine space proves the inclusion.

Thus, given any live-space POVM $(E_a)$, choose $t_{aj}\ge0$ with

$$D_r(E_a)=\sum_j t_{aj}P_j,\qquad \sum_{a,j}t_{aj}P_j=I.$$

For a nonzero effect, first divide by its trace and then rescale the convex decomposition. Zero effects use zero coefficients. In particular $\sum_{a,j} t_{aj}=d$. For general measurable outcomes one may take the trace measure of the POVM and its positive trace-one matrix density, apply this construction pointwise and integrate. Coefficients can be chosen Borel by using the first affinely independent simplex containing the point in a fixed enumeration, with barycentric coordinates on that simplex.

### A short finite proof at smaller efficiency

For a direct proof of the main theorem without any integration one can instead use the preceding net with $r=p$. Enlarge it by closing each vector under conjugation of its projector by all $d^2$ cyclic shifts and phase powers, retaining multiplicities. If $J$ is the resulting list length, $\sum_j P_j=(J/d)I$. Indeed averaging over the phase powers first deletes off-diagonal entries in the computational basis, and averaging over shifts equalizes the diagonal.

Use the parent $G_j=(d/J)P_j$. For label $j$ output $a$ with probability $t_{aj}$, from the decomposition at $r=p$. This is feasible since $\sum_a t_{aj}P_j\le I$, so $\sum_a t_{aj}\le 1$. The simulated effects are $(d/J)D_p(E_a)$. The unused probability can respond with the vacuum distribution as below. This proves existence at $\eta=d/J>0$ with no dependence of the parent on future measurements. We now return to $r=p/q$ to get the sharper efficiency (2).

### Cap responses

Use normalized Haar measure $\mu$ on unit vectors $z$ and the parent $d\,P_z\,d\mu(z)$, $P_z=|z\rangle\langle z|$. Write $C_j=\{z:\operatorname{tr}P_jP_z\ge q\}$. A response for an ordinary live label $a$ is

$$f_a(z)=q\sum_j t_{aj}\mathbf 1_{C_j}(z).$$

It is nonnegative and satisfies the pointwise budget

$$\sum_a f_a(z)\le\sum_{a,j}t_{aj}\operatorname{tr}P_jP_z=1. \tag{3}$$

This bound uses POVM completeness even for overlapping caps. For $x=\operatorname{tr}P_jP_z$ the Haar density is $(d-1)(1-x)^{d-2}$ on $[0,1]$, as follows by normalizing independent complex Gaussians and taking the first squared modulus divided by the sum. The cap has mass $(1-q)^{d-1}$ and conditional mean of $x$ equal to $q+(1-q)/d$. Unitary invariance about $P_j$ fixes the transverse entries. Hence

$$\int_{C_j}P_z\,d\mu(z)=(1-q)^{d-1}D_q(P_j),\qquad
\int f_a(z)d\,P_z\,d\mu(z)=\eta D_p(E_a). \tag{4}$$

In the last integral $d$ multiplying $P_z$ is the dimension. We used $D_q D_r=D_p$.

Now take an arbitrary flag-space POVM $M_a$ with live compression $E_a$ and vacuum probability $v_a=\langle\perp|M_a|\perp\rangle$. Coherences between these blocks have zero expectation on a channel output. Use the unused mass in (3) by responding with law $(v_a)$. The integrated effect becomes

$$\eta D_p(E_a)+(1-\eta)v_a I=T^*(M_a).$$

This accounts for every outcome, including measurements that mix live and flag subspaces. The same proof works with measures in place of the sums over $a$.

Finally group $z$ by the membership vector $(\mathbf 1_{C_j}(z))_j$. Integrate $d\,P_z$ over each cell against $\mu$. This is a finite POVM independent of $M$, and all of the responses are constant on each cell. No approximation enters this discretization. In particular (2) is at most one, also immediate by the binomial theorem.

## 3. One auxiliary and the two different experiments

Choose $q=(1+p)/2$ for definiteness. At each site $i\in S$ apply the channel $T_i$ of Section 2 to $\rho$ with $d=d_i$ and efficiency $\eta_i$ from (2). Leave the remaining site $h$ intact. The result is $\sigma$.

*Ordinary tests.* Imagine measuring each finite parent $G^{(i)}$ on the original $\rho$ once. For the tuple $\lambda$ of parent outcomes define the unnormalized operator on $h$ by partial tracing $\rho$ against $\bigotimes_{i\in S}G^{(i)}_{\lambda_i}$. It is positive by testing on vectors at $h$. The traces of these operators sum to one. Draw $\lambda$ with these trace weights and drop zero weights. Each site in $S$ uses its own response from Section 2. Site $h$ uses the Born rule on its normalized conditional state, which is just a fixed function of $\lambda$ and its local measurement. The probability of every joint outcome equals the expectation on $\rho$ of the product of the pulled-back effects, hence the probability on $\sigma$. This is a classical shared variable with independent local responses. One can even use the same argument with $S$ equal to all sites (and $k=N$ in Section 1), in which case no conditional quantum state is needed.

*Filters on the auxiliary alone.* Since $\sigma$ is a local-channel image of $\rho$, the closure argument of Section 1 applies to every successful filter on $\sigma$, including ones with flag coherences. This is where the stronger CHSH-preprocessing hypothesis of LMR is essential.

*Filters acting jointly on the input and auxiliary.* Project the flagged sites onto their live spaces and combine these projections with the local filters of $\mathcal F$. The all-live substate is $(\prod_{i\in S}\eta_i)\rho_p$. The resulting unnormalized excess is at least $g\prod_{i\in S}\eta_i/2$ by (1). Since the excess is at most twice the success probability, the latter is at least

$$\frac{g}{4}\prod_{i\in S}\eta_i>0.$$

The successful event is announced before setting choices. Joint success can be checked once, using a single combined local filter per laboratory. The ordinary model allows responses depending on the full local measurement. One cannot condition that model on a setting-independent hidden success instruction for an arbitrary later experiment.

Conversely a fully separable $\tau$ could be prepared from shared randomness and local states. Appending it cannot help an auxiliary in $\mathcal C_{12}$ violate the preprocessed bound, by resolving the mixture into its product components. This completes the characterization.

## 4. Efficiency comparison for the parent construction

For fixed $d$, write $\eta_{\rm fin}(p)$ for the supremal efficiency admitting a common finite parent for the channel in Section 2. For $1/2<p<1$,

$$d p(1-p)^{d-1}\le\eta_{\rm fin}(p)\le d(1-p)^{d-1}. \tag{5}$$

The lower bound follows by letting $q$ decrease to $p$ in (2) in the sense of a supremum. We make no assertion of finite attainment at that limit. Relative to the projective upper bound of [Sekatski, Eq. (16)](https://arxiv.org/abs/2304.08548), the ratio therefore tends to one as $p$ tends to one.

For completeness, a short upper bound uses the yes effects $\eta D_p(P)$ for each rank-one projector $P$ on the live subspace (the other outcome includes vacuum). Write the parent effects as $g_j\xi_j$ for states $\xi_j$ with $\sum_jg_j=d$. Test the simulated yes effect against $P-pI$ and average over Haar $P$. Since each response is in $[0,1]$, pointwise domination gives

$$\eta(1-p)/d\le\sum_jg_j\int [\operatorname{tr}(P\xi_j)-p]_+\,d\mu(P)\le (1-p)^d.$$

The second inequality follows by convexity from pure $\xi_j$ and integration of the same overlap density. The bound concerns this parent simulation, without any claim of optimal success for activation.

## 5. A check with an explicit entangled seed

Take the two-qubit Werner input in LMR Eq. (15) at $u=7/10$ and the four-qubit PPT seed of their Eqs. (17)–(18). The seed's membership in $\mathcal C_{12}$ is established there. Using the order $A'A''B'B''$, it is $\frac1{16}\sum_{ij}R_{ij}\sigma_i\otimes\sigma_j\otimes\sigma_i\otimes\sigma_j$ in the $I,X,Y,Z$ convention, with first row $(9,3,3,3)/9$ and three more rows $(1,-1,3,-1)/9$. Apply the channel on Alice's two seed qubits together with $p=49/50$, $q=99/100$, $d=4$. Here we compute the margin directly, so no use of the conservative choice in Section 1 is necessary.

Condition on the live block. Local projection of each input and corresponding primed qubit onto $|\Phi^+\rangle$ leaves the unnormalized double-primed state $\sum_j c_j\sigma_j\otimes\sigma_j/64$. Indeed the contractions give $\tfrac14$ times the partial trace against the globally transposed Werner state on the primed pair. The Werner correlations are $-u$ on each common Pauli axis and local depolarization multiplies each nonidentity Pauli product in the seed by $p$. Thus

$$c_0=1-pu/3,\qquad c_X=c_Z=p(1+u)/3,\qquad c_Y=p(1/3-u).$$

Use $Z,X$ and $(Z+X)/\sqrt2,(Z-X)/\sqrt2$ on the two remaining qubits. The positive CHSH value has square $8(c_X/c_0)^2=5551112/1338649>4$. The total success probability is $\eta c_0/16=38181/200000000000$. This example illustrates the cost in probability. The theorem is an existence statement and gives no uniform rate over input states.
