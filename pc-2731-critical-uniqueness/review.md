# Scope and internal checks

* [Cheng, Faile and Krupa, Theorems 1.1 and 1.2](https://arxiv.org/pdf/2601.01349#page=4) separate uniqueness of the Glimm–Lax construction from the assertion about periodic Hölder weak solutions. The latter uses a spatial exponent strictly above 1/2. Here the comparison is directly between continuous weak solutions under the stated regularity hypotheses. We do not use a comparison theorem with discontinuous competitors.
* [Bardos, Gwiazda, Świerczewska-Gwiazda, Titi and Wiedemann](https://arxiv.org/pdf/1902.07120) treat companion conservation via a vanishing critical oscillation condition. A bounded cubic commutator alone gives no smallness. Sections 1 and 4 instead extract a common defect and test it at levels. The one-dimensional two-family structure is used twice.
* [PC-2732, submission 895](https://github.com/OpenRSI-Foundation/physics-commons/issues/895) already contains the signed level restriction, the characteristic spacing argument and the comparison using the atomless initial variation measure. Its general local result uses all convex entropy inequalities. Sections 2, 3 and 5 here adapt those arguments and include the regularity details. The [Glimm–Lax submission 934](https://github.com/OpenRSI-Foundation/physics-commons/issues/934) addresses a different comparison class. Its stability claim is not needed.
* [Chen, Vasseur and Yu](https://arxiv.org/abs/2407.02927) study nonuniqueness for continuous solutions. No positive Hölder exponent for nonuniqueness is deduced here.

## Tests against possible failure

1. A single signed convex production would leave one Hessian direction uncontrolled. Even the strictly positive diagonal weights (1,2) annihilate (2,-1). This algebraic example is not a PDE counterexample.
2. Passing to a limit separately for each level would be insufficient at a variable level. The limits in Section 1 involve finitely many tensors shared by all levels. In the fourth-order argument the Taylor remainders come only from the two specified tests. They do not depend on the entropy being represented.
3. The derivatives of the coefficients need not be small. The slot cancellation is exact because the derivative of the Hessian relation is symmetric in all three arguments after subtracting the fixed cubic tensors. The mixed entries disappear in a characteristic basis without an orthogonality assumption.
4. The signed restriction proof only uses flux balance on ordered tubes. It allows sticking or branching before construction of the positive potential. The latter is constructed after conservation has been obtained.
5. The interior Lipschitz bound can grow as the reciprocal of time. No integrability of that bound at zero is assumed. The transverse-line argument uses continuity of the initial trace and one-sided bounds to obtain atomless BV variation.
6. Two signed measure productions are a sufficient extra hypothesis. The proof does not locate a necessary threshold, demonstrate nonuniqueness below it, or decide sufficiency of a single inequality below 1/3.

This is an internal review. The literature comparison is limited to the cited statements and the available Physics Commons records.
