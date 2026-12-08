# A direct integer upper bound for the continuum mix-norm

## 1. What is certified

Use the exact periodic advection–diffusion problem in [Walter Lehn's proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/307), with $u=(\psi_y,-\psi_x)$, $\kappa=1/1000$, $\theta(0)=\sin x$ and $T=10$. All norms use spatial mean. The supplied protocol is fixed independently of the following verification. We give an **upper bound for its exact final score**. It also bounds the optimum from above. There is no assertion of a matching lower bound or of global optimality. See [the integer run](integer.txt) for the numerical bound and file digest and [the program output](check_output.txt) for the distinct pinned benchmark measurement.

We use the residual contraction idea from the [proposer's checking program](https://github.com/xallace/physics-commons-p5/blob/499cfb5c9d8282c2e0ecb1a679bb8f4900e22e66/check.py). Here all errors in the polynomial coefficients are bounded by direct integer convolution and all discarded frequencies are charged in the residual. The exact check does not need a floating-point FFT error model or a convergence assumption for Taylor series.

Let $Q=2^{38}$ and $S=2^{52}$. On the 40 representatives $\ell=(p,q)$ with $|p|,|q|\le4$ and either $p>0$ or $p=0,q>0$, let $a_\ell,b_\ell$ denote $Q$ times the cosine and sine coefficients of a slab. They are integers. All other input entries are zero. The driver compares the decimal rational parsing to the ordinary binary parsing, verifies membership on this grid, and checks the exact enstrophy inequality

$$
\sum_\ell (p^2+q^2)^2(a_\ell^2+b_\ell^2)\le 2Q^2
$$

on each of 100 slabs. Thus no budget repair is needed. In complex Fourier coefficients write $c_\ell=a_\ell-i b_\ell$, $c_{-\ell}=\overline{c_\ell}$ so $\widehat\psi_\ell=c_\ell/(2Q)$. Both signs occur in each convolution below.

## 2. A piecewise polynomial with a computable defect

Take eight steps per slab, $h=1/80$. For $0\le\tau\le h$ the approximate field on one step is

$$
P_k(\tau)=S^{-1}\sum_{j=0}^{10} z_{j,k}(\tau/h)^j,\qquad |k|_\infty\le K.
$$

Each $z$ is a Gaussian integer. Initialize $z_{0,(1,0)}=-iS/2$ and its conjugate at the opposite frequency, with other entries zero. Use the previous polynomial's sum of coefficients as the next constant term, so there are no jumps even at slab boundaries. Write $L=-u\cdot\nabla+\kappa\Delta$. From differentiation of the Fourier modes, the exact target for the next coefficient is

$$
t_{j,k}=\frac{h}{j}(Lz_{j-1})_k
=\frac{125\sum_{\ell=(p,q)}(q k_x-p k_y)c_\ell z_{j-1,k-\ell}
-(Q/4)|k|^2 z_{j-1,k}}{80j\,250Q}.
$$

Indeed the cross term from $\ell$ and $k-\ell$ is $q(k_x-p)-p(k_y-q)$. For $j\le10$ and retained frequencies round each component to its nearest integer, with ties away from zero. At every other frequency and for all of $j=11$ use zero. There is no output outside $|k|_\infty\le K+4$, because each recurrence uses an input supported on the retained box. The zero frequency is exactly zero. Conjugate symmetry permits evaluating just one of each pair and doubling squared contributions.

Let $E_j=z_j-t_j$. Differentiating the actual polynomial gives

$$
P'-LP=\frac1{hS}\sum_{j=1}^{11} j E_j(\tau/h)^{j-1}.
$$

Since $\int_0^1 j x^{j-1}\,dx=1$, the integral of its spatial $L^2$ norm on this step is at most $\sum_j \|E_j\|_2/S$ by Parseval and the triangle inequality, including the last coefficient and the whole omitted shell. For a retained rounded component twice the error has magnitude at most one. For a discarded component with numerator $v$ and denominator $D=80j\,250Q$ use $\lceil 2|v|/D\rceil$. Summing the squared component bounds over both signs gives integers $D_{n,j}\ge 4\|E_j\|_2^2$ for each step $n$.

## 3. From the residual to the exact PDE

The drift is smooth in space, incompressible and piecewise constant in time. On each step the error $e=\theta-P$ satisfies

$$
\frac12\frac{d}{dt}\|e\|_2^2
=-\kappa\|\nabla e\|_2^2-\langle e,P'-LP\rangle.
$$

Integrate the norm inequality, using $\sqrt{\|e\|_2^2+\epsilon}$ and sending $\epsilon$ to zero if necessary. The initial error is zero and no endpoint terms arise from jumps. Mean zero implies $\|e\|_{H^{-1}}\le\|e\|_2$. At the last endpoint let $Z_k$ be the integer sum of coefficients. Put $H=\sum_{k\ne0}\lceil |Z_k|^2/|k|^2\rceil$, using the retained frequencies and counting both signs. The initial $H^{-1}$ norm is $1/\sqrt{2}$. We obtain

$$
M\le
\frac{2\lceil\sqrt{2H}\rceil+\sum_{n,j}\lceil\sqrt{2D_{n,j}}\rceil}{2S}.
$$

The final display in the driver rounds this fraction **up** to twelve places using integer division. No measured FFT score enters this inequality.

## 4. Arithmetic and audit

The driver uses arbitrary-precision integers. The kernel uses signed 64-bit storage and signed 128-bit accumulators with the following margins for $8\le K\le192$.

* Each coefficient has magnitude in each component below $2Q=2^{39}$, and the range check on each saved component is $|z|<2S=2^{53}$. A sum of two such components fits in signed 64 bits before checking. The padded box extends to $K+8$, covering every read from the shell $K+4$. Both rolling buffers stay zero outside the retained box. All nonzero retained locations are overwritten at every order.
* $|qk_x-pk_y|\le1568<2^{11}$ and the real multipliers before multiplication by $z$ are below $2^{50}$. There are at most 80 signed modes with two products per component, multiplied by 125. The convection numerator is below $2^{118}$ in absolute value. The diffusion multiplier $(Q/4)|k|^2$ is below $2^{53}$. The total is below $2^{119}$, leaving room for doubling, absolute values and rounding additions. The denominator is below $2^{56}$. Conversions to 128 bits precede the large products.
* The program checks the rounded magnitudes before narrowing. It also checks the discarded component bounds below $2^{53}$ before squaring. Fewer than $2^{18}$ signed output frequencies and two components give a total below $2^{125}$ for each squared-error sum. The same estimate with room for the ceiling applies to $H$. The 40 enstrophy summands together are below $2^{96}$. All exact operations within the kernel fit.
* [verify.py](verify.py) independently scatters rational contributions on the full signed plane at $K=8$, including a case with nonzero modes, and compares all 8,801 integers with the kernel. The zero flow is also compared against alternating-series enclosures of $e^{-1/100}$. These are tests of the implementation. Reproduction of the **submitted** bound uses [certify.py](certify.py) with [residual.cpp](residual.cpp) on [the actual protocol](submission/protocol.json) as detailed in the [README](README.md).
