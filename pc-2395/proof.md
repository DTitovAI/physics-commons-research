# A symmetry test using unlabelled excited pairs in wurtzite ZnO

**Partial result for PC-2395.** An exciton energy is an electron–hole gap minus a binding energy, with further exchange and optical shifts. A symmetry assignment to the lowest exciton therefore need not identify the highest valence band. Here is a reduction to **one independent symmetry label** and an alternative test using a binding difference. Both tests are conditional. I also give two realizations of the same energy data with opposite answers. For the other experiment see [the four-wave mixing analysis](optics.md).

## 1. Inputs and hypotheses

Throughout, 7 and 9 denote hole symmetries $\Gamma_7$ and $\Gamma_9$. The common conduction band has symmetry $\Gamma_7$. Use the two alternatives in the question, with the deeper valence band C of symmetry 7 in both. The index 7 below refers to the near-edge 7 family. Write $U_i$ for the corresponding one-electron gap and $B_i>0$ for the 1s binding before exchange. Set

$$D_i=U_i-B_i,\qquad G=U_9-U_7,\qquad b=B_7-B_9.$$

Positive $G$ means $\Gamma_7,\Gamma_9,\Gamma_7$ in decreasing valence-electron energy. Negative $G$ means $\Gamma_9,\Gamma_7,\Gamma_7$. I leave the letters A and B off spectral lines when inferring this sign.

The eight nominal inputs, in meV, are from the zero-stress Tokyo Denpa entries of Wagner et al., Table III [W]. Interpret the mode types in that table as specified below. Discard the proposed valence labels.

| Quantity | Symbol | Energy |
|---|---|---:|
| First in-plane transverse mode | $t$ | 3375.38 |
| First in-plane longitudinal mode | $l$ | 3377.35 |
| Second in-plane transverse mode | $u$ | 3381.50 |
| Axial transverse line of symmetry $\Gamma_1$ | $z$ | 3375.04 |
| Sorted $n=2$ pair | $P,Q$ | 3422.6, 3428.0 |
| Sorted $n=3$ pair | $J,H$ | 3431.2, 3438.5 |

These are published spectral assignments, some relying on line analysis. In particular a peak observed in axial geometry need not itself be a $\Gamma_1$ line. I assume the indicated line types, a genuine pair at each $n$, and applicability to the bulk low-temperature limit at zero field and strain. Residual strain and sample dependence need separate controls. The analysis does not establish these assumptions.

**Eight-input model.**

1. In the space of one component of each in-plane bright doublet, the two lowest eigenvalues of the bare Hamiltonian $D$ are $D_7,D_9$ in unknown order. Additional levels can be included above them. The first two eigenvalues of $T=D+\kappa vv^*$ are $t,u$, and $l$ is the first eigenvalue of $L=T+\lambda vv^*$, with $\kappa\ge0,\ \lambda>0$. This is a common optical direction, with no fit of either coefficient. Section 2 explains how a zero of the dielectric function suffices.
2. The axial line bounds $D_7\le z$. This follows if it is an eigenvalue of the axial 7 block with bare minimum $D_7$ and positive semidefinite exchange. The usual 1s product rules give $\Gamma_1+\Gamma_2+\Gamma_5$ for a 7 hole and $\Gamma_5+\Gamma_6$ for a 9 hole. The axial dipole has symmetry $\Gamma_1$. The product rule alone cannot identify the observed peak.
3. Each of the two excited pairs contains one line of each parent. With no initial pairing across $n$, impose
$$E_{i,n}=D_i+B_i\left(1-\frac{1+\epsilon_{i,n}}{n^2}\right),\qquad |\epsilon_{i,n}|\le r,\quad n=2,3.$$
All four deviations can vary independently. This is a bound on deviations in units of $B_i/n^2$. It must cover any unremoved fine structure at those lines. I test $r=0.15$, motivated by the accuracy estimate around (38) of [W]. That estimate is approximate. A strict bound on every deviation is an extra hypothesis.
4. Each input may vary independently within $e$ of nominal. Use $e=0$ and $e=0.05$ meV. The latter is a sensitivity test at the scale of the reported spectral resolution. Resolution by itself supplies no such bound on combined calibration, rounding and model errors. A subscript $-$ or $+$ on an input denotes an endpoint of this box.

The model uses a finite-dimensional Hermitian space. Its dimension above the first two states is unrestricted. The sharpness statements below concern exactly these inputs and assumptions. Extra data or microscopic relations can narrow the range.

## 2. A product bound before exchange

Write $d\le f$ for the two lowest bare levels. In the entire box $z<t<l<u$. The positive perturbations give $d\le t,\ f\le u$. Choose a unit vector $w$ in the span of the first two bare eigenvectors perpendicular to $v$. With $m=w^*Dw$ we have $Tw=Lw=Dw$, hence $f\ge m\ge l$. Since $D_7\le z<l$, this proves $d=D_7$ and $f=D_9$. In particular $d<t$. The same identification would already follow from $z<t$ and interlacing for the transverse update alone.

The variance of $D$ in $w$ is $(m-d)(f-m)$. It equals the variance of $T$ there because both the means and the norms of the images coincide. As $(T-tI)(T-uI)$ is positive semidefinite, this variance is at least $(m-t)(u-m)$. The difference of the two scalar products is affine in $m$, of slope $d+f-t-u<0$. Evaluate at $l\le m$ to obtain

$$\boxed{(l-d)(f-l)\ \ge\ (l-t)(u-l)=W.}\tag{1}$$

This argument tolerates extra levels sharing the direction. The minimax and variance inequalities are elementary. What matters here is evaluating the affine difference at the measured longitudinal line. In particular $f-d\ge2\sqrt{W}$. The minimum of $W$ over the specified error box is $W_*=(l_- -t_+)(u_- -l_-)$. First take $t=t_+$ and $u=u_-$. Then $l_+$ is still below their midpoint. This gives $f-d>5.7185$ meV at nominal input and $>5.5715$ meV at $e=0.05$.

**Why this applies to a dielectric zero.** Suppose $T>0$ and, in the first gap, the relative dielectric function has the form

$$F(E)=1+K v^*\big[(T-EI)^{-1}+(T+EI)^{-1}\big]v,\qquad K>0.$$

This includes the two-level in-plane algebra of (40), (41), (44) of [W] with $v=(a,1)$ in their assignment. For instance if $D=\mathrm{diag}(d,f)$ and $v=(a,1)$, $v^*(T-EI)^{-1}v=[d+a^2f-(1+a^2)E]/[(t-E)(u-E)]$. Adding the expression at $-E$ recovers the squared-frequency denominator. At $F(l)=0$, put $\lambda=K/(1+K v^*(T+lI)^{-1}v)>0$. The determinant lemma puts $l$ in the spectrum of $L$ and rank-one interlacing makes it the lowest eigenvalue since $l<u$. No rotating-wave approximation or common value of $\lambda$ at different zeros is needed. A positive scalar background at $l$ can likewise be absorbed. This reduction requires real pole and zero energies in a lossless effective description.

Independent updates need not obey (1). Take $D=\mathrm{diag}(z,t)$ and raise only the first entry to $u$. In the ordered eigenbasis of $T$, choose an independent positive rank-one update with equal squared components $(l-t)(u-l)/(u+t-2l)$, so that the determinant at $l$ vanishes. This realizes the three nominal modes with a bare gap of just $0.34$ meV. For near alignment, one can compare to an ideal common-direction triple and charge upper bounds on operator-norm deviations to the corresponding energy budgets by the min-max principle.

## 3. The two excited pairs have to match

For any parent $D_i\le u$ the binding allowed by an $n$ line lies in
$$\frac{n^2(E-D_i)}{n^2-1+r}\le B_i\le \frac{n^2(E-D_i)}{n^2-1-r}.$$

A crossing would assign $Q$ and $J$ to the same parent. Its lower bound from $Q$ minus its upper bound from $J$ is at least

$$\frac{4(Q_- -u_+)}{3+r}-\frac{9(J_+ -u_+)}{8-r}>1.9397\ {\rm meV}.$$

Indeed $4/(3+r)>9/(8-r)$, so the minimum occurs at the largest allowed bare energy. Thus $P,J$ have one parent and $Q,H$ the other. This is a consequence of the bounds, with no assumption of continuity of the labels across $n$.

## 4. A single tag determines the sign

Put $A=9/(8+r)$ and $C=9/(8-r)$, both greater than one. These capital letters are constants in the formulas below. 

**Case I. The lower excited pair of lines $P,J$ has parent 7.** Subtract its two energy formulas to get
$$J-P\ge(5-13r)B_7/36.$$
Also $B_9\ge A(H-u)$ from $f\le u$. Use $G=H-J+[(1+\epsilon_{9,3})B_9-(1+\epsilon_{7,3})B_7]/9$. Hence

$$G\ge H_- -J_+ +(A-1)(H_- -u_+) -\frac{4(1+r)(J_+ -P_-)}{5-13r}.\tag{2}$$

This gives $G>0.2742$ meV at nominal inputs and $G>0.0130$ meV with the stated box. The second margin is small. If in addition $|v_7|\le |v_9|$ on the two bare levels with $v_9\ne0$, the choice of $w$ in Section 2 gives $m\le(d+f)/2$. Then $d\ge2l-u$. A stronger lower bound is
$$G\ge H_- -J_+ +(A-1)(H_- -u_+) -(C-1)(J_+-2l_-+u_+)>4.6082\ {\rm meV}$$
in the box. This extra condition enters only this improvement.

**Case II. The higher lines $Q,H$ have parent 7.** Put $x=l-d,\ y=f-l$. We have $xy\ge W$. From $B_7\ge A(H-d)$ and $B_9\le C(J-f)$, both $b$ and $-G=b-(x+y)$ obey, for $k=0,1$ respectively,

$$b-k(f-d)\ge A(H_- -l_-)-C(J_+ -l_-)+2\sqrt{(A-k)(C-k)W_*}.\tag{3}$$

Here the term outside the square root increases with $l$ since $C>A$. The root is the arithmetic-geometric mean bound on $(A-k)x+(C-k)y$.

| Input allowance (meV) | Case I lower bound on $G$ | Case II lower bound on $-G$ | Case II necessary $B_7-B_9$ |
|---|---:|---:|---:|
| 0 | 0.27429 | 6.49561 | 12.22327 |
| 0.05 | 0.01304 | 6.36278 | 11.94318 |

The displayed bounds are rounded down in meV. In particular an independent upper bound $B_7-B_9\le11.94$ meV would select $\Gamma_7,\Gamma_9,\Gamma_7$ under the stated conditions. This is a one-sided test. A large binding difference alone does not identify a parent by this implication. The 62.5 and 61.6 meV estimates in [W] use a series assignment and related data. Using their difference as an independent prior would short-circuit the test.

## 5. Which bounds are sharp?

The right sides of (2) and of (3) for each $k$ are **individual infima** in the eight-input model for both boxes. The coefficients are allowed to vary freely. Sharpness does not extend automatically to the additional overlap condition, to other physical constraints one might measure, or to a fixed microscopic Hamiltonian.

For a realization take $d<t<l<f<u$. In two dimensions write $T=\mathrm{diag}(d,f)+v v^*$. Give $v$ squared components
$$p_1=\frac{(t-d)(u-d)}{f-d},\qquad p_2=\frac{(t-f)(u-f)}{d-f}.$$
Both are positive and the characteristic polynomial is $(t-E)(u-E)$. If $(l-d)(f-l)>(l-t)(u-l)$, let $m=(p_1f+p_2d)/(p_1+p_2)$. Expanding the inequality gives $m>l$. The update $L=D+\eta vv^*$ with
$$\eta=\frac{(l-d)(f-l)}{(p_1+p_2)(m-l)}>1$$
has first eigenvalue $l$ by the same determinant computation. Indeed the determinant there increases from $(t-l)(u-l)<0$ at $\eta=1$. For $d<z$ take the axial shift to be $z-d$. The effective $L$ condition here is the eigenvalue hypothesis in Section 1. Requiring a finite positive bare $K$ with a specified dispersive background in Section 2 imposes an additional restriction. In particular $\eta$ can diverge in the limiting construction.

For (3) set $t=t_+,\,u=u_-,\,l=l_-,\,j=J_+,\,h=H_-$. Take
$$x_0=\sqrt{W_*(C-k)/(A-k)},\qquad y_0=W_*/x_0.$$
Increase $x_0,y_0$ by arbitrarily small positive amounts to $x,y$ and put $d=l-x,\ f=l+y,\ B_7=A(h-d),\ B_9=C(j-f)$. The necessary strict orderings hold already at the limit, including $d<z$ for nominal $z$. The deviations for the nominal $Q,P$ lines, $4(1-(E-D_i)/B_i)-1$, have absolute values less than 0.11 there. These checks follow by bounding each root between adjacent multiples of $10^{-10}$ as in [limits.py](limits.py). Thus the examples are feasible in a neighborhood. They approach (3) separately for each $k$.

For (2) take $p=P_-,\,j=J_+,\,h=H_-,\,u=u_+$ and keep $t,l,z,Q$ nominal. Choose
$$B_7=36(j-p)/(5-13r),\qquad d=j-(8-r)B_7/9.$$
The two deviations for 7 are $-r,+r$. Let $f$ tend to $u$ from below and $B_9=A(h-f)$. The deviation at $Q$ has magnitude below 0.05 at the limit. Since $d<t$, at $f=u$ we have $(l-d)(u-l)>W$, so the strict test holds nearby and (2) is approached. This extremum uses very unequal couplings.

This proof also supplies **actual counterexamples** to a larger tolerance in the general model. At $r=0.15,e=0.10$ or $r=0.16,e=0$, put $f=u-10^{-9}$ meV in the Case I construction. The same lower pair still has parent 7, yet $G$ is respectively about $-0.2482$ and $-0.4981$ meV. [limits.py](limits.py) verifies exact determinants and deviations. These extreme parameters serve to test the hypotheses, without claiming that such parameters describe ZnO.

## 6. Two finite examples with the same extra optical lines

The sign ambiguity does not require sending an effective coefficient to infinity. Here is one common set of 1s optical blocks for both choices, including additional longitudinal and axial energies from [W]. This is an existence example within a two-level reduction per polarization. In meV choose

$$d=3375.023356,\quad f=3381.087239,\quad d_C=3420.537761,\quad\kappa=0.389441755,\quad a^2=0.97827286.$$

For in-plane light take $D=\mathrm{diag}(d,f)$, $v=(a,1)$, $T=D+\kappa vv^*$ and the dielectric equation of Section 2 with $K=6.162393639$. For axial light use $\mathrm{diag}(d,d_C)$, $v=(\sqrt{1-a^2},a)$, $2\kappa$ in the transverse Hamiltonian and $K=11.208304728$ in the same dielectric convention. These are effective coefficients. No equality with the parameters fitted in Table V of [W] is assumed.

| Block | Lower transverse | Lower longitudinal | Upper transverse | Upper longitudinal |
|---|---:|---:|---:|---:|
| In-plane | 3375.38 | 3377.35 | 3381.501017 | 3391.70 |
| Axial | 3375.04 | 3375.23 | 3421.30 | 3432.30 |

Each root lies within $10^{-5}$ meV of the number printed here. This is calculation precision only. The in-plane upper transverse value differs from the nominal table value by about $0.00102$ meV. The high axial transverse energy is a model-sensitive input in [W]. See [witness.py](witness.py) for exact polynomial signs. For the zeros the polynomial used is
$$\det(T^2-E^2 I)+2K v^*[\det(T)\operatorname{adj}(T)-E^2T]v,$$
obtained by multiplying $F$ by its denominator in dimension two. Two disjoint positive brackets with sign changes exhaust the two positive roots of the quadratic in $E^2$.

Hold both blocks fixed. The following assignments reproduce exactly the four nominal excited energies within the allowed deviation model.

| Lines of 7 | $B_7$ | $B_9$ | $G$ | Largest absolute deviation |
|---|---:|---:|---:|---:|
| $P,J$ | 63.45 | 64.40 | 7.013883 | < 0.087 |
| $Q,H$ | 71.40 | 56.25 | -9.086117 | < 0.048 |

This comparison changes the electronic gap and binding together, leaving the low bare exciton energies fixed. It does not give two fits to the full strain, field and nonlinear data. A mass-dependent relation tying exchange or optical strength to binding can supply extra information. Both examples permit C to stay lowest in valence-electron energy, for instance by choosing its binding to be 60 meV.

## 7. What to check in a crystal

In [W], Table III, the nominal in-plane separation $u-t$ grows by $21.7-20.4=1.3$ meV/GPa, and $Q-P$ by $23.9-22.7=1.2$ meV/GPa. Continue the parents smoothly at zero stress. The difference between the derivative of the **signed** excited splitting $E_{9,2}-E_{7,2}$ and the derivative of $u-t$ is $-0.1$ in Case I and $-2.5$ in Case II. Taking each quoted parenthetical uncertainty once as a rectangular tolerance leaves a minimum absolute mismatch of $1.1$ meV/GPa in Case II. This is a conditional exclusion if an independent model bounds the mismatch strictly below that value. The quoted fit errors are not deterministic bounds. Strain dependence of binding, exchange and the deviations could account for a mismatch.

The free-exciton circular-polarization test in Ding et al. [D] favors 7 for the lowest exciton. In their selection and weak-field model the lower weak line is observed in $\sigma^+$, while a 9 parent would predict $\sigma^-$. The symmetry of a bound 1s parent and the sign of $G$ are distinct questions in this inverse problem. Both finite examples have the same lowest 1s parent. A test on a resolved excited pair would add the missing assignment. One possibility is to track a symmetry-resolved axial partner together with its transverse member under field and stress, checking for the nearby C resonance and interseries mixing. A line location or a non-detection alone does not suffice.

On a common low-strain sample, remeasure the eight energies, establish a total error budget and validate the channel and Rydberg assumptions. Independently assign one of $P,Q,J,H$ by a resolved multiplet, or obtain a one-sided constraint on $b$ from a continuum-edge or independent binding measurement. Recompute (1)–(3) for that sample. If the intervals overlap or fail the tests, report that outcome. The [four-wave mixing tests](optics.md) explain why existing published intensity comparisons cannot simply be used as that tag.

[Sources](sources.md) · [Internal checks and limitations](review.md) · [Exact numerical bounds](check.py)
