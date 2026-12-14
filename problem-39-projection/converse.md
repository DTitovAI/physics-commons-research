# The limit of a single, selection-independent trial field

This is a converse to a precise sufficient criterion in [Sections 2–4](proof.md). It is not a converse to the existence of stationary points of the separated relaxation.

Let $\lambda_{41}(R)$ count real multiplicity in the exact energy spectrum. Define $\beta(v)$ as the supremum of $|N_e(v)|/\|S_e\|_{\infty,\mathrm{op}}$ over the pure Fourier and mean tests of Section 1. The common-budget criterion is
$$
 \exists K>0,\ v:\quad \lambda_{41}(R)\ge -K,\qquad G_R(v)>K\beta(v).    \tag{C}
$$
This threshold is monotone by the min–max principle. The operator on solenoidal no-slip fields is the negative Stokes form divided by $R$ plus bounded symmetric production. It has compact resolvent by compactness of the form-domain embedding. The first inequality in (C) gives a damping bound for every choice of at most forty amplitudes. The previous construction even works for forty-one.

**Claim.** The infimum Reynolds number for (C) is in $[500.88,500.89]$. The lower exclusion uses just two shear tests and therefore still holds for a reduced test list containing those two with their sharp strain constants, provided the same spectral budget is used.

## 1. Two spectral inequalities

Put $R_0=500.88$, $K_0=0.755749$, $d_1=0.63536$, $d_2=K_0-d_1$. Write
$$
 q(y)=1+2d_1\cos(2\pi(y+1/2))+2d_2\cos(4\pi(y+1/2)).
$$
We certify
$$
 \operatorname{ind}_+(G_{R_0}+K_0\|\cdot\|^2)\le40,\qquad
 -R_0^{-1}\|\nabla v\|^2-\int q(y)v_1v_2\le0\quad\text{for every }v.      \tag{D}
$$
Consequently $K\ge K_0$ in (C) at $R\le R_0$. Testing by the mean shears of indices 2 and 4 gives
$$
 G_R(v)\le G_{R_0}(v)\le
 \sum_{j=1}^2 2d_j\int v_1v_2\cos(2j\pi(y+1/2))
 \le K_0\beta(v).
$$
This rules out strict inequality. Bounds using different choices of tail forces, extra slack from linear interactions, or selection-dependent states need not obey (C).

## 2. Complete-space upper bounds

For the first form in (D) at most six mean modes contribute positive inertia, and for the second none do. At harmonic $n\ge7$, the viscous cost from the horizontal derivative alone exceeds $(1/2+K_0)\|v\|^2$, which bounds the inviscid part of either form. For $n=1,\ldots,6$ put $h=nk$. In the parity convention of Section 4 of the main note, the two forms on a complex clamped shape $F$ have the structure
$$
 -h\int Q\,\operatorname{Re}(i F'\overline F)
 +\sigma\int(|F'|^2+h^2|F|^2)
 -R_0^{-1}\int(|F''|^2+2h^2|F'|^2+h^4|F|^2).
$$
Use $(Q,\sigma)=(1,K_0)$ in the first. For the second, in $x=2y$ replace
$1-2d_1\cos(\pi x)+2d_2\cos(2\pi x)$ by its degree-30 Taylor polynomial $Q$. The uniform error is at most $2K_0(6.3)^{32}/32!<\epsilon=2\cdot10^{-9}$ by the order-31 Taylor formula. Use $\sigma=\epsilon/2$ for an upper bound by $2|v_1v_2|\le |v|^2$. In either case $|Q|\le3$. The second parity sector gives identical inertia by a phase change.

Use the complete basis $F_j''(y)=P_j(2y)$, $j\ge2$, with both primitives taken from the left wall and with the sector phases as before. Indeed the two clamping conditions at the right wall amount to orthogonality of $F''$ to affine functions. The primitive of $P_j(2y)$ is $(P_{j+1}(2y)-P_{j-1}(2y))/(2(2j+1))$, valid for $j\ge1$. On series supported at degrees at least $m\ge1$ its $L^2$ operator norm is at most $1/(2m-1)$. In the orthonormal basis this follows by adding the norms of the two weighted shifts with weights $1/(2\sqrt{(2j+1)(2j\pm1)})$.

Split at $N=32$. For the high part $Y$ on indices $j\ge N$ let $a=1/(2N-1)$, $b=a/(2N-3)$. Then $\|Y'\|\le a\|Y''\|$, $\|Y\|\le b\|Y''\|$. Since $h<23$ and
$$
 3\cdot23ab+K_0(a^2+23^2 b^2)<R_0^{-1}-10^{-3},
$$
the pure high block is bounded above by $-\eta\|Y''\|^2$ with $\eta=10^{-3}$.

Write $A$ for the exact low block and $C$ for the low-high coupling matrix, with the cross term $2X^\top C Z$ for low coefficients $X$ and high coefficients $Z$. The high derivative norm squared is $\sum_{j\ge N} Z_j^2/(2j+1)$. Completing squares bounds the whole form above by the low form
$$
 X^\top\left(A+\eta^{-1} C\operatorname{diag}(2j+1) C^\top\right)X .       \tag{E}
$$
Thus the full positive inertia is at most that of (E). All cross entries vanish for $j\ge N+34$ by orthogonality. The two primitives move degrees by at most two and multiplication by a degree-30 polynomial moves degrees by at most thirty.

The second part of [verify.py](verify.py) constructs these finite matrices by the Legendre recurrence for multiplication by $x$. It encloses each coefficient using integer intervals, then counts signs in symmetric elimination on (E). The [verified upper counts](checks.txt) for $n=1,\ldots,6$ are $4,4,4,3,2,0$ and $0,0,0,0,0,0$. Doubling for real multiplicity and adding the means proves (D). The infinite tail was eliminated by an inequality, with no numerical truncation assumption.
