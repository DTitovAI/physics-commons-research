# 5. Leading coefficients with and without a center twist

Use [section 4](4-twists.md), with **all four lengths fixed** as $b\to\infty$. Let $\mathcal V$ be the Riemannian volume of $G$ for the stated metric. The lattice still uses probability Haar. Write $\tau_{\rm tr}$ for the spanning-tree count of the four-torus graph, retaining parallel edges, and take $\tau_{\rm tr}=1$ for a single vertex. For $d>3$,
$$
 Z[1]\sim
 \frac{|Z(G)|^4 (2\pi)^{dl/2} I_G}
 {\mathcal V^{l+4}(v\tau_{\rm tr}^2)^{d/2}}\,
 b^{-d(3v-1)/2}. \tag{16}
$$
For SU(3) in the defining representation and a nontrivial time-space twist $c_i=\omega^{w_i}$ with $w\in\mathbb F_3^3$,
$$
 Z[c]\sim
 \frac{3(2\pi)^{12v}}{\mathcal V^{3v}\det \Delta_w}\,b^{-12v}. \tag{17}
$$
Here $\Delta_w$ is the positive adjoint covariant graph Laplacian at a twisted flat configuration. Its determinant is given below. Thus the power four in (12) is accompanied by a positive coefficient depending on the shape and twist. The difference of a particular Fourier-weight fraction from $1/27$ can have cancellations. For the neutral fraction all the leading corrections have the same sign.

## Periodic case

In the tree gauge of section 4 use four holonomies and the $l$ other unfixed links, writing the latter as reference link times $\exp y_e$ in a geodesic chart. The total action without $b$ bounds from below a positive fixed-shape constant times
$$
 \sum_e \operatorname{dist}(U_e,U_e^\circ)^2+
 \sum_{i<j} A([H_i,H_j]).
$$
The second term follows from the sheets. For the first term invert the triangular placings of section 4. Each free link is a fixed word in retained faces and holonomies. Replacing the faces by identities gives the reference since none closes both directions. Bi-invariance bounds the word change by a finite sum of face distances including repetitions. Faithfulness and compactness give global comparability of the chord and geodesic distances. Squaring and summing gives the stated bound. The part away from center neighborhoods is therefore $o(b^{-dl/2-d})$ by section 4, integrating the free-link distances as Gaussian bounds. The part outside any fixed small geodesic charts for those free links is exponentially small.

There are $|Z(G)|^4$ identical neighborhoods by shifting all closing links in any direction by a center element. At the identity write $H_i=\exp X_i$. Put $Y=\sqrt b\, y$, $W_i=b^{1/4}v^{1/4}X_i/L_i$ with lengths $L_i$. The combined Euclidean Jacobian is $b^{-dl/2-d}$ since $\prod L_i=v$. In these variables the density is dominated up to a fixed factor by
$\exp[-c(|Y|^2+F(W))]$
by the preceding estimate and (15). It is integrable. The Haar factors tend to $\mathcal V^{-(l+4)}$ after extracting the Jacobian.

Let $D_1$ be the ordinary real curl restricted to the $l$ free link columns with the four anchors excluded. Write $h_i$ for the indicator that an edge in direction $i$ crosses the closing seam. The scaled plaquette logarithms tend pointwise to
$$
 (D_1 Y)_{ij}(x)+h_i(x_i)h_j(x_j)L_iL_j\,v^{-1/2}[W_i,W_j].
$$
Indeed at zero free-link perturbation only double closings contribute, with leading commutator the bracket. The derivative in $y$ tends to the ordinary curl. The scaled action tends to one half the squared norm of this affine expression. The image of $D_1$ equals the full curl image, since one can subtract a gradient to kill the tree values and then the four curl-free seam fields to kill the anchors. The part of $h_i h_j$ perpendicular to this image is the constant $1/(L_iL_j)$. Write $h_i=1/L_i+\partial_i u_i$ with $u_i$ periodic. The difference from the constant is the curl of the two components $u_i h_j$ in direction $j$ and $-u_j/L_i$ in direction $i$. Thus integrating $Y$ gives precisely
$$
 (2\pi)^{dl/2}\det(D_1^*D_1)^{-d/2} e^{-F(W)} .
$$

For the determinant we use the calculation in [issue 6454, section 5.4](https://raw.githubusercontent.com/DTitovAI/physics-commons-research/1966efbd4fca0e095c292da37962be9c260d9578/pc-141-ym-e1-thermal-resolution/5-asymptotic.md). On each nonzero scalar momentum the full curl is exterior multiplication by the forward difference vector and has three nonzero squared singular values equal to the Laplacian eigenvalue. Their product over all momenta is $(v\tau_{\rm tr})^3$ by the matrix-tree theorem. The kernel basis consisting of rooted gradients and four seam fields has Gram determinant $\tau_{\rm tr}v^2$, since projecting the seams off gradients leaves constants of squared norms $v/L_i^2$. Its minor on the tree and anchors is unimodular. Completing orthonormal kernel columns to an orthogonal matrix and taking complementary minors therefore divides the full nonzero product by $\tau_{\rm tr}v^2$ on restricting to the free columns. Thus $\det(D_1^*D_1)=v\tau_{\rm tr}^2$. This proves (16) by dominated convergence. Noncentral flat tuples including non-toral ones have already been controlled by (15).

## Twisted case

For SU(3) the clock and shift argument of section 4 gives precisely **nine** gauge orbits of minima. Choose a twisted spatial direction, fix its holonomy and the temporal holonomy up to simultaneous conjugation, then choose independently one of three central factors for each of the other two holonomies. The centralizer of the fixed pair is the three-element center and leaves these choices distinct. The tree construction identifies solutions with those based tuples up to conjugation. Equivalently, parallel transport of one vertex gauge determines the gauge at every vertex of the connected lattice, with path consistency ensured by the same central face words and the matched holonomies. Every orbit has stabilizer of order three.

Here work in **all** link variables. The adjoint connection is flat because the face holonomies are central. In Lie coordinates with parallel transport to a common corner the derivative of the corrected face logarithm is the covariant curl. This follows by differentiating the four factors of each face, with inverse edges contributing the negative transported variation. The differential of the vertex gauge action is the covariant gradient up to sign. Their composition vanishes. In a cut gauge the adjoint holonomies commute and their complex simultaneous modes have phases
$$
             (r,s w_1,s w_2,s w_3)/3,\qquad
          (r,s)\in\mathbb F_3^2\setminus\{(0,0)\}
$$
in turns, counted with repetitions. Indeed the eight nonidentity clock-shift monomials form a basis of the complexified Lie algebra. Conjugation by the clock reads off the shift exponent, and conjugation by a power of the shift reads off the negative clock exponent times that power. The central factors disappear. Reparametrizing the two exponents gives the display. This is the familiar fractional momentum construction for irreducible twists, see [García Pérez, González-Arroyo and Okawa](https://arxiv.org/abs/1708.00841).

For each displayed mode $\theta$ and $0\le k_i<L_i$, set
$$
 h(k,\theta)=4\sum_{i=0}^3\sin^2\!\left(\pi(k_i+\theta_i)/L_i\right).
$$
All $8v$ such numbers are positive. Their product is $\det\Delta_w$ in (17). Indeed on each shifted Fourier mode the gradient is multiplication by the difference vector of squared length $h(k,\theta)$ and the curl is exterior multiplication by that vector. The real determinants are unchanged by complexification. There are exactly $8v$ tangent directions along the orbit, and $24v$ normal directions. The product of the nonzero Hessian eigenvalues of the action is $(\det\Delta_w)^3$. In the metric used here no extra factor of two enters the Hessian.

The volume of one orbit is $\mathcal V^v\sqrt{\det\Delta_w}/3$ by the gradient Jacobian and the stabilizer order. This Jacobian is constant along the orbit by invariance. The Hessian is strictly positive on the normal space. In a fixed sufficiently small tubular neighborhood, rescale the normal variable by $\sqrt b$. Taylor expansion is uniform along the compact orbit and the integrand is bounded by a Gaussian after rescaling. The complement of the nine neighborhoods has exponentially small weight. Each normal integral contributes $(2\pi/b)^{12v}(\det\Delta_w)^{-3/2}$. Multiply by nine orbits, the orbit volume and $\mathcal V^{-4v}$ from link Haar measure to obtain (17). The calculation includes periods one and two because the difference symbols include the closing phases and the original edge multiplicities.

In particular the power laws here do not justify replacing the measurements in section 2 by a calculation at a fixed number of lattice sites.

[Next, the different target on central quotients](6-local.md)
