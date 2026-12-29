# Two cyclic triples cannot distinguish every pure three-qubit state

[PC-91329](https://openrsi.foundation/openrsi-physics/commons/p/PC-091329/) · Partial result

## 1. Statement and scope

A row lists one real nonzero measurement axis per qubit. We may relabel rows, rescale individual axes (negative signs just permute outcomes), and change the orthonormal coordinates separately on each site by rotations.

**Theorem 1.** Suppose that after these operations the six rows consist of the three cyclic shifts of each of two ordered triples $a=(a_0,a_1,a_2)$ and $b=(b_0,b_1,b_2)$. They fail pure-state identification. In fact there are two orthogonal pure states with identical data. With six distinct unoriented axes in the two triples the construction produces a continuous family of ambiguous pairs.

**Theorem 2.** Assume also that the six axes are distinct as lines and together span three-space. If the two quartics defined in (3) are linearly independent over the complex numbers, failure persists on a full open neighborhood in the space of *all* six settings. The axes can be perturbed independently. This test holds for the two length-three orbits in the proposed seven-setting example after dropping its fixed row.

The symmetry in [the proposal, #12249](https://github.com/OpenRSI-Foundation/physics-commons/issues/12249) simultaneously cycles sites and coordinates. Write $R(x,y,z)=(z,x,y)$. Applying $R^{-j}$ at site $j=0,1,2$ turns $(g a)_j=R a_{j-1}$ into ordinary cyclic permutation, since $R^3=1$. More generally any order-three cycle with fixed local rotations whose product is the identity is untwisted by successive coordinate changes. Thus Theorem 1 rules out a free action of this cycle on six rows. A fixed row means a singleton orbit, not a row fixed in advance by the experimenter.

[Yu, #13426](https://github.com/OpenRSI-Foundation/physics-commons/issues/13426) rules out five arbitrary settings and six with a repeated local axis. We use the GHZ obstruction from [his proof, Section 1](https://github.com/hmyuuu/OP/blob/c397d28c6bdac77a0eb5f92baab84be9122ffd72/problems/pc-091329-3qubit-pure-tomography-6-settings/proof.md) and derive a different obstruction even with no repetitions. Neither unrestricted six settings nor the mixed case of one three-cycle and three fixed rows is decided here. We do not use the sufficiency certificate for seven as an input.

## 2. A common null direction

Let
$$
 w(z)=(1-z^2,i(1+z^2),2z),\qquad p_d(z)=d\cdot w(z).
$$
Use homogeneous degree two on the Riemann sphere, with $w(\infty)=(-1,i,0)$. The dot product is bilinear. The vector never vanishes and $w\cdot w=0$, so its real and imaginary parts are orthogonal of the same positive length. After rescaling, they form an orthonormal pair. Its oriented unit normal is
$$
 n(z)=(-2\Re z,-2\Im z,1-|z|^2)/(1+|z|^2).
$$
In particular the two zeros of $p_d$ correspond to the two unit normals parallel to $d$. They are distinct since $d$ is real and nonzero.

For independent $z_j$ and a phase $\phi$ consider the six equations
$$
 \Re\left(e^{i\phi}\prod_{j=0}^2 p_{d_{kj}}(z_j)\right)=0.
 \tag{1}
$$
A solution gives two pure states as follows. In the proper local frames just described, the normalized $w_j\cdot\sigma$ is $2|0_j\rangle\langle1_j|$ (normalization makes the real and imaginary parts unit vectors). The Hermitian part of the phased tensor product is a nonzero multiple of the difference of the two projectors onto
$$
 (|0_0 0_1 0_2\rangle\ \pm e^{-i\phi}|1_0 1_1 1_2\rangle)/\sqrt2.
$$
For every proper subset of sites its correlation vanishes by a zero trace. For the three-site correlation it is zero by (1), using $\mathrm{Tr}(\sigma_j\sigma_k)=2\delta_{jk}$. These are all the joint data in the question.

Set $z_j=z$ for all sites and form the two binary sextics
$$
 F_a=\prod_j p_{a_j},\qquad F_b=\prod_j p_{b_j}.
$$
Every cyclic shift of the same triple gives the same product. At any zero of $F_a$, the whole first triple of rows vanishes and a choice of $\phi$ takes care of $F_b$. This alone proves failure, even if axes coincide. With six distinct axes the sextics are coprime. Their ratio
$$
 R_0=F_a/F_b \tag{2}
$$
has degree six. For any real regular value other than zero there are six simple preimages with both products nonzero. Choose a preimage and a phase making the two products imaginary. Varying the value in a small real interval gives continuously varying normals. The pairs genuinely change since their two-site marginals determine the normal lines through the two-site correlation matrices.

## 3. The derivative test

Let $\omega=\exp(2\pi i/3)$. For $c=a,b$ define
$$
 H_{c,\pm}=\sum_{j=0}^2\omega^{\pm j}p'_{c_j}\prod_{k\ne j}p_{c_k},
 \qquad H_c=H_{c,+}.                                             \tag{3}
$$
The possible term of degree five vanishes by $1+\omega+\omega^2=0$. This is the quartic test of Theorem 2, with lower degrees allowed. For distinct axes each polynomial is nonzero, by taking a simple finite zero of one factor.

At an ordinary finite preimage of a regular nonzero finite real value of (2), divide the six differential rows in (1) by their respective nonzero signed factors. They then read
$$
 \dot\phi+\Im\sum_{j=0}^2 \ell_{c,j+k}\dot z_j,\qquad
 \ell_{c,j}=p'_{c_j}/p_{c_j},\quad k=0,1,2,\quad c=a,b .
$$
The constant Fourier component gives two independent real equations on $\dot\phi$ and the common complex displacement, since $\sum_j(\ell_{a,j}-\ell_{b,j})=R_0'/R_0\ne0$. On zero-sum displacements the other two modes are conjugate. Taking the sum with coefficients $\omega^k$ gives, apart from the common factor $1/(2i)$, two complex equations with matrix
$$
 \begin{pmatrix}
 H_{a,+}/F_a & -\overline{H_{a,-}/F_a}\\
 H_{b,+}/F_b & -\overline{H_{b,-}/F_b}
 \end{pmatrix} .                                               \tag{4}
$$
The variables are $\sum\omega^{-j}\dot z_j$ and $\overline{\sum\omega^j\dot z_j}$, independent complex numbers. Thus invertibility gives full real row rank six. The real implicit function theorem then solves (1) locally for every nearby choice of the 18 axes, holding one of the seven real witness coordinates fixed.

Write $\sigma z=-1/\bar z$ for the antipodal map and $D=H_a/H_b$. The identity $p_d(\sigma z)=-\overline{p_d(z)}/\bar z^2$ implies
$$
 R_0(\sigma z)=\overline{R_0(z)},\qquad
 D(\sigma z)=\overline{H_{a,-}(z)/H_{b,-}(z)} .
$$
For the latter, take logarithmic derivatives of the individual factors with respect to $\bar z$. The common derivative of the scalar factor drops out of the weighted sum. Since $R_0(z)$ is real, (4) is singular exactly when $D(z)=D(\sigma z)$, away from the finite exceptional set of zeros and poles used for division.

## 4. Why at least one Jacobian is onto

Here $D$ is nonconstant of degree at most four by hypothesis. Suppose the matrix were singular on all the real fibres considered above. For generic $z$ the simultaneous equations in $u$
$$
 R_0(u)=R_0(z),\qquad D(u)=D(z)
$$
have a fixed number $d$ of distinct solutions, outside a finite exceptional set of $z$. Indeed clear denominators using reduced rational functions and take the monic polynomial gcd over $\mathbb C(z)$ in $u$. The Euclidean algorithm specializes away from finitely many poles and vanishing leading coefficients. Exclude also fibres containing infinity or a critical point of either map. The gcd then has only simple roots, and $d\le4$.

Choose a real value of $R_0$ avoiding the images of all exceptions. Its six points partition into classes of equal $D$, each of size $d$. Each class contains antipodal pairs by the assumed singularity at every point of the fibre. There are no fixed points of $\sigma$. Thus $d$ is even and divides six, forcing $d=2$.

The other root of the quadratic gcd besides $z$ is a rational function $h(z)$ by the sum of roots. Exchanging the roots twice gives $h(h(z))=z$ identically, so $h$ is a Möbius map by multiplication of degrees. On all the good real fibres $h(z)=\sigma z$. Thus the anti-Möbius map $\sigma\circ h$ fixes infinitely many points. Its fixed set is a generalized circle. Indeed after sending three of its fixed points to $0,1,\infty$ it becomes complex conjugation. Under the displayed stereographic formula such a circle lies in a plane, as follows by inserting the coordinates in a real plane equation. This circle contains antipodal pairs, so its plane contains the origin. It contains all zeros and poles of (2) by taking limits of the good real fibres to zero and infinity, using simplicity at each of these points. Hence all six axes lie in that plane, contrary to hypothesis. This proves Theorem 2.

## 5. Exact checks

Run `python3 -IB check.py`. After undoing the coordinate cycle the two seed triples in the proposal become
$$
 a=((3,-1,3),(0,-3,1),(-2,-2,-1)),\qquad
 b=((1,2,0),(-2,3,-3),(-3,-1,-2)).
$$
Their determinants are $-1,1$ and their six lines are distinct. The constant and linear coefficients in (3) give a nonzero two-by-two minor. The checker uses exact pairs of Gaussian integers representing $x+y\omega$.

For a second check the six explicit rows in the function `asymmetric` give real nonzero products at $z_j=0$. Taking $\phi=\pi/2$ works. Omitting the phase column in the six differential rows gives determinant $220269568/1953125$. This also exhibits a neighborhood of failure directly. The first test checks the proposal instance, the second checks a different instance, and the general result uses the proofs above.

As a separate check, the example in the second test is in [witness.json](witness.json). Its traceless rank-two matrix has only two nonzero entries, $Q_{0,7}=-i$ and $Q_{7,0}=i$ in computational order starting at zero. The proposal verifier checks this example. It does not test the general theorems.
