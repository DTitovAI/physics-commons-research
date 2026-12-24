# YM-E3 | A directional defect criterion and two-period control of centered observables

**Partial result.** This note proves sufficient estimates. In particular it does **not** verify their input in the weak-coupling limit, construct the requested continuum theory or prove the Yang–Mills mass gap. The baseline and the sources of the method are specified in [part 5](5-comparison.md).

## Theorem A. From one size to all larger rectangular sections

On periodic three-dimensional boxes use a common action and normalization at a given cutoff. Let $Z(t,A,B)$ be positive, symmetric in the three integer sides, and for each transverse section $(A,B)$ let $Z(t,A,B)=\operatorname{Tr} S_{A,B}^t$ for a nonnegative self-adjoint trace-class transfer with a simple positive top eigenvalue $\lambda_0$. The same transfer must work at every time length. Write $v_i=\lambda_i/\lambda_0$ with multiplicities, $v_0=1$ and $m_{\rm lat}=-\log v_1$, interpreted as infinite for rank one. These hypotheses are the full-section conditions (M1)–(M2) of [Francescato](https://hexagonmath.org/pdf/2612.03348v1#page=5).

Set
$$
D_s=\log\frac{Z(s,2s,2s)^2}{Z(2s,2s,2s)}.
$$

For any integer $s\ge20000$, the following are sufficient on **every** rectangle $A,B\ge2s$, without an aspect restriction on the two spatial sizes.

| If $D_s$ is at most | Then $s\,m_{\rm lat}$ exceeds $c_*$ equal to |
|---:|---:|
| 0.13285 | 0.0058 |
| 0.1328 | 0.013 |
| 0.1301 | 0.14 |

Also $D_s\le0.1301$ at any $s\ge200$ gives $c_*=0.075$. For every row, $R_t=\sum_{i>0}v_i^t\le\exp(-c_*t/s)$ whenever $t\ge\lfloor 68\max(A,B)/125\rfloor$. The spatial gap assertion has no such time restriction.

**Proof.** [Part 2](2-growth.md) fits the half-period input by two spectral levels, moves the short endpoint without remeasuring and pays for each matched spatial extension. [Part 3](3-certificates.md) controls the accumulated cost by finitely many bands with outward rational rounding and supplies the full table. In the uniform row of Francescato's Table 1 the corresponding guarantee at 0.1301 and $s\ge20000$ was 0.000084. Here 0.14 refers to the same product. This comparison is between lower estimates.

## Application to the Wilson transfer

For defining SU(2) with isotropic weight $\exp(b\,\mathrm{ReTr}\,U_p)$, $b>0$, the hypotheses can be seen directly. Use product Haar probability on spatial links. On a section, $W$ multiplies by the product of spatial plaquette weights, $C$ is the tensor product of the single-link convolution operators with kernel $\exp(b\,\mathrm{ReTr}(UV^{-1}))$, and $\Pi$ averages simultaneous vertex gauge transformations. The one-step transfer is $\Pi W^{1/2} C W^{1/2}\Pi$ on the physical space. Indeed a temporal link at each vertex implements a gauge change between the adjacent slices. Integrating these links gives $\Pi$, and the two half spatial weights combine on gluing. Periodic gluing therefore gives the asserted trace. This is the usual Wilson construction, also used in [Yu, Section 2](https://raw.githubusercontent.com/hmyuuu/OP/0f40d6c7c9f360bedbc95591d15dce06c09a6b28/problems/PC-141-YM-E1/proof.md).

In unit-quaternion coordinates the single-link kernel is $e^{2b\,u\cdot v}$. Its expansion in tensor powers has positive coefficients and the sum of the traces of the feature kernels is $e^{2b}$ since $|u|=1$. The expansion is uniformly absolutely convergent, proving positivity, trace class and the trace formula including one step. Products, bounded half weights and the projection preserve the positive trace-class factorization. The averaged kernel is strictly positive everywhere. The compact self-adjoint operator has a positive top eigenvalue since the constant trial vector has positive form. A real maximizing vector cannot change sign, since passage to absolute values would strictly increase its form. Every nonnegative maximizing eigenvector is strictly positive almost everywhere by the kernel. Two orthogonal such real maximizers are impossible, giving simplicity. Symmetry follows by relabeling the axes, using orientation invariance. No sector of the physical trace is discarded. A constant per plaquette cancels from $D_s$.

## Theorem B. Conditional physical gap

Take a joined sequence of spatial squares and time periods as in [part 4](4-limit.md), with $a\downarrow0$, $ab\to2/g_{\rm YM}^2>0$ and physical side $aM\to\infty$. Suppose one fixed row of Theorem A holds on that sequence for some suitable $s=s(a)$ with $as\le D<\infty$. Put $\gamma=c_*/D$.

For a Wilson-matched cyclic OS hierarchy satisfying the **two fixed separation, dense linear family and shorter-period growth hypotheses of part 4**, its Hamiltonian has unique vacuum and no spectrum below $\gamma$ on the orthogonal complement. A nonzero limiting centered vector also gives a finite upper bound from its measured ratio. The same argument applies to the scalar sector alone with the hypotheses restricted to its dense linear family. In the absence of identification, [part 1](1-ratios.md) states only what a scalar ratio can certify.

**Proof.** Equation (7) of [part 4](4-limit.md) controls the vacuum error of the connected two-point function under separately optimized centers. Its factor is attained on two levels. Apply Theorem A for the full trace, use the stated shorter-period condition and pass the vacuum inequality to the two limiting separations. The bounded quadratic form (8) determines the lower spectral bound. This uses no independent assumption of uniqueness of the limiting vacuum.

## What is missing

A fixed coupling or a sequence with $as$ diverging cannot justify a fixed positive physical bound by this argument. We have no cutoff-uniform estimate of the required interacting $D_s$ at bounded physical size, no construction of the full local matched hierarchy and no proof here of the nonzero prescribed scalar normalization. Neither YM-E3 nor PC-141 is settled.
