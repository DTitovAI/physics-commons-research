# Identical finite energy data, opposite asymptotic orders at the same continuous edge

Denis Titov · Independent researcher · PC-1362

### 1. What microscopic information can be lost?

Fix the Hamiltonian below, its two Gibbs preparations and their common heating bath. Measure the full mean energy per column after the thermodynamic limit. Write $G$ for equilibrium minus current energy and $x,y$ for the preparations, with $G(y,0)>G(x,0)>0$.

**Theorem.** For every finite prescription of nonnegative times and finite orders of time derivatives there are two periodic local reversible dynamics A and B with the same allowed moves and identical prescribed energy data for **both** preparations. All local clock rates lie in $[1,2]$ and their differences can be made arbitrarily small in supremum norm. The energy curves can also be made uniformly arbitrarily close on the whole positive half-line. Both dynamics have continuous observable edge 2, yet
$$
 \lim_{t\to\infty}|G(y,t)/G(x,t)|=
 \begin{cases}0 &\text{A},\\
 K_-(y)/K_-(x)>2 &\text{B}.
 \end{cases}
$$
In A the further preparation gains a whole inverse power of time. In B both powers agree. In each experiment a single generator applies at both temperatures. The period of the rates may depend on the prescription. Section 5 extends the obstruction to adaptive observations.

### 2. A fixed decorated ladder

Take two copies indexed by $\chi=\pm1$ of an even spin ring $s_i=\pm1$. Each bond has $n_i=2$ binary labels on even bonds and one on odd bonds. Set $w=(3/2,1/2)$. The Hamiltonian is the sum over layers of
$$
 -\sum_i {\bf1}_{s_i s_{i+1}=(-1)^i}\sum_{\ell=1}^{n_i}\log w_{a_{i\ell}}.
$$
The bath has inverse temperature 1. For initial inverse temperature $b>1$ put
$$
 W(b)=\tfrac12[(3/2)^b+(1/2)^b],\quad m=(\log W)',\quad m_*=m(1)=\tfrac34\log3-\log2,\quad R=m(b)-m_*,
$$
$$
 q=(W-1)/(W+1),\qquad p=2q/(1+q^2),\qquad A_0=(p-q)/2,\quad v=pq.
$$
Here $m_*>0$ and $m'$ is a strictly positive variance. Choose $q=x=1/8$ and $q=y=\sqrt5-2$. Both determine unique $2<b_x<b_y<3$ by the values of $W$ at 2 and 3. Summing out labels yields bond weight ratios $W^2,W^{-1}$ for positive relative to negative spin product. Products thus have means $p,-q$ and are independent in the infinite chain. On the ring one conditions on product one, and the complementary product of means vanishes for each fixed block in the limit. Bath spins are uniform independent since $W(1)=1$. Conditional bath labels are independent with probabilities $w_a/2$ on active bonds and $1/2$ otherwise.

Use these independent Poisson clocks.

* A common unit clock on each bond simultaneously sends each layer's pair to $(\chi s_{i+1},\chi s_i)$. In each layer resample the two **outer** adjacent label groups conditionally at the bath. The central product and labels stay fixed.
* At each site of each layer reset its spin to a fair sign and resample both incident groups conditionally, at rate $1+u_\chi$.
* Each bond of each layer resamples only its own labels at rate $\lambda_{\chi,h,j}$, with parity $h=e,o$ and slot $j$ among bonds of that parity.

The common spin map is an involution preserving the uniform spin measure. In the stationary flux the two conditional outer weights for old and new labels enter symmetrically. The central weights agree. The other updates are conditional heat baths. This proves reversibility, and resets and label updates give finite-volume irreducibility. Take rings through multiples of the period. The probability of influence from distance $l$ at fixed time is bounded by a tail $\sum_{k\ge l/C}(Ct)^k/k!$ by counting paths of local clocks of bounded rate and range. This justifies the local limit and period averages. Marginals retain their own closed evolution despite the shared clocks.

### 3. The edge of the total energy

Let $B_{\chi,h}(t)$ be the slot average of $e^{-\lambda_{\chi,h,j}t}$. With $z=2(1-\cos\theta)$ define
$$
 F_\chi(q,z)=\frac{(1+v)(A_0-\chi v)+v(\chi-A_0)z}{(1+v)^2-vz(4-z)},\qquad
 I_\chi(q,t)=\frac2\pi\int_0^\pi e^{-2tz}(1-z/4)F_\chi(q,z)\,d\theta .
$$
The exact formula is
$$
 4e^{2t}G(q,t)=\sum_{\chi=\pm1}e^{-2u_\chi t} H_\chi(q,t),\quad
 H_\chi=m_* I_\chi+e^{-2t}\left[\tfrac32 m_*(p+q)+R\{2(1+p)B_{\chi,e}+(1+q)B_{\chi,o}\}\right]. \tag{1}
$$

For the derivation let $C_d$ be the layer's spin correlation averaged over origins. The initial $C_{2j+1}=A_0(-v)^j,\ C_{2j+2}=(-v)^{j+1}$ follow by multiplying bonds. The half difference $D$ of even and odd adjacent correlations starts at $(p+q)/2$. The two exterior exchanges bring the same sum of distance-two correlations to either parity, the interior exchange leaves the product invariant and either reset kills it. Thus $D(t)=D(0)e^{-(4+2u_\chi)t}$. On setting $c_d=\chi^{d-1}e^{2(1+u_\chi)t}C_d$ the endpoint updates give
$$
 c'_1=2(c_2-c_1),\qquad c'_d=2(c_{d-1}+c_{d+1}-2c_d)\quad(d>1).
$$
The bounded reflected generator has cosine functions $\cos((d-1/2)\theta)$ with eigenvalues $-2z$. Summing the initial cosine series gives the real part of $(A_0e^{i\theta/2}-\chi v e^{3i\theta/2})/(1+v e^{2i\theta})$. Multiplication by $\cos(\theta/2)$ and cosine inversion give $c_1=I_\chi$. In particular $|I_\chi|\le1$ by the reflected walk.

Active labels per bond average $(3+C_1+3D)/4$. An initial excess $R$ conditional on activity survives only until the first incident reset, exterior exchange or label refresh. Prior to this event activity cannot change. Survival has probability $e^{-(4+2u_\chi+\lambda)t}$ independently of the initial state. Subsequent conditional means are bath means, since spins ignore labels. This proves (1) for the entire Hamiltonian. At zero each $H_\chi=m_*(2p+q)+R(3+2p+q)$ increases strictly with $q$.

Near zero $z\sim\theta^2$. Gaussian scaling gives
$$
 I_\chi=\frac{K_\chi+O(t^{-1})}{\sqrt{2\pi t}},\quad
 K_\chi=F_\chi(q,0)=\frac{q(1-4\chi q-q^2)}{2(1+3q^2)}.
$$
When $K_\chi=0$ the numerator is $\partial_zF_\chi(q,0)/(4t)+O(t^{-2})$, by the Gaussian second moment. The rational denominator is bounded below by $(1-v)^2$ and the contribution outside any neighborhood of zero is exponentially small. Now $K_+(x)>0$, $K_+(y)=0$ since $y^2+4y=1$, and $\partial_zF_+(y,0)=v(1-A_0)/(1+v)^2>0$. Also $K_-(y)>2K_-(x)>0$ by substitution. In A set $(u_+,u_-)=(0,\delta)$ and in B $(\delta,0)$ with any small $\delta>0$. Only the slower layer contributes to the leading term. All signs are eventually positive and the two claimed limits follow independently of the label clocks. The edge refers to the observed spectral contribution, without an assertion about the full generator gap.

### 4. Matching observations exactly

Start with both $u$ zero. Complete the prescribed data at each positive time to derivatives of orders $0,\ldots,d$ and at zero to orders $1,\ldots,d$, at both temperatures. The value at zero is automatic. Write $M$ for the number of scalar conditions per temperature, adding one positive time if empty. Give each parity $M$ equal slots with distinct rates $\lambda_j=1+j/(M+1)$, initially identical across parities and layers.

Adjust only the $2M$ plus-layer label rates in each alternative. Match $4e^{2t}G$ to reference data, equivalent by triangularity to matching $G$. At the reference, a slot derivative contributes the corresponding column of
$$
 L(q,:)=R(q)(2(1+p),1+q),\qquad q=x,y
$$
times $-t e^{-(2+\lambda_j)t}/M$. The matrix $L$ is invertible because $(1+p)/(1+q)=(1+q)/(1+q^2)$ increases between $x$ and $y$. The jet evaluations of the time functions are also invertible. A vanishing combination would, after removing $t e^{-2t}$, yield at least $M$ zeros counted with multiplicity, including the order at zero reduced by one. A nonzero sum of $M$ exponentials with distinct real exponents has at most $M-1$ such zeros by division by one exponential, differentiation and Rolle induction. Here one may also use a polynomial of degree at most $M-1$ in $e^{-t/(M+1)}$ after another nonvanishing factor. The entire Jacobian is their tensor product up to ordering.

The implicit function theorem on each of the two branches gives exact matches for all sufficiently small positive $\delta$ with all adjusted rates still in $(1,2)$. Rates converge to the common reference. Uniform convergence of energies follows from (1), bounded $H_\chi$ and bounded $t e^{-2t}$. This proves the theorem. A fixed bound on the period is not imposed.

### 5. Adaptive choices of times

Consider deterministic queries for a finite derivative order of either energy at any finite time. A fixed reference uses slots $j\ge1$ of weights $2^{-j}$ and rates $1+2^{-j}$, with zero shifts. These frequencies can be realized on each parity by giving position $k\ne0$ slot $1+\nu_2(|k|)$ with $\nu_2$ the exponent of two. Assign the origin arbitrarily. The spin marginal ignores slots and the label correction in (1) averages directly, so the reference data exist as spatial limits. Time derivatives pass through the sum by bounded rates.

Every finite transcript along this reference path can be matched **exactly by periodic alternatives of both kinds**. For its completed list take the first $M$ slots as variables on the plus layer. The preceding zero count applies with nonzero column weights $2^{-j}$. For $J\ge M$ keep slots through $J$ and replace the tail by one slot of weight $2^{-J}$ at rate $3/2$. This has an implementation of period $2^J$ per parity. The finitely many changes of the baseline $B$ jets tend to zero, since the removed mass is $2^{-J}$ and rates are bounded. Treat those changes as independent small parameters in (1), retaining the exact exponential shift factors and the first $M$ variable slots. The same invertible Jacobian at zero shifts and zero changes gives exact solutions for sufficiently large $J$ and sufficiently small positive $\delta$. Both periodic alternatives use the same slot assignment.

Thus no deterministic rule with a uniform finite query budget can always decide between A and B on the periodic class of unknown period. Follow the reference answers. Every prefix is possible on that class, so the rule must stop by its budget, and the final transcript fits both answers. If termination is required also on the reference itself, the same argument needs no uniform budget. No such extension is claimed for unbounded stopping on a periodic-only domain. This concerns energy observations alone. Knowledge of the rates, a fixed period bound or an exact curve on an open interval are different inputs.

### 6. Explicit finite certificate

For times 1, 2, 3 take three equal slots in each parity with $e^{-\lambda}$ equal to $1/6,1/4,1/3$ and $\delta=10^{-18}$. At integer $k$ the required change of the two plus-layer parity means is
$$
 L^{-1} e^{2k+2u_+ k}(1-e^{-2\delta k})
 \begin{pmatrix}H_s(x,k)\\H_s(y,k)\end{pmatrix}
$$
where $s$ is the shifted layer evaluated at baseline label rates. The attached interval check bounds $\|L^{-1}\|_\infty<400$. From (1), $|H_s|<10$. Each change is bounded by $\epsilon=400\cdot3\cdot3^6\cdot6\delta\cdot10$. For each parity the first three power sums $S_i$ of the three desired nodes are therefore within $3\epsilon$ of baseline. The monic cubic with coefficients $-S_1,(S_1^2-S_2)/2,-(S_1^3-3S_1S_2+2S_3)/6$ changes sign across each original node plus or minus $10^{-3}$ uniformly in that box. All three intervals are disjoint inside $(e^{-2},e^{-1})$. Newton identities give exactly the required means. This is an existence certificate with explicit rate brackets, without rounding the target data to equality.
