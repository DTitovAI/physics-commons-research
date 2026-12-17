# PC-3543 · Technical work log

The [technical record](trace.jsonl) uses UTC recording times. Later versions supersede earlier drafts. See the [README](README.md) for replay commands.

1. Read the public formulation together with the within-state theorem and the distinction between an indecomposable and a general metastate. Compared the fluctuation literature with the local probe method from our PC-4160 work. See [Section 7](proof.md).
2. A test relying on overlaps of two independently sampled labels can miss a nonatomic diagonal. Instead, condition on a threshold of the common pure self-overlap and compare two whole kernels. Checked the distinction between a fixed-disorder mean and its response over the product support.
3. Derived reconstruction twice, first by a log transform and then by a recursion on mixed moments. Checked orthogonality of 64 unrestricted and 32 even characters on six spins. The test populations agree at mean 1/2 and separate at 7/10 and 3/4 under a common tilt.
4. Binned the disorder on finite cells. A chain of pair responses in units of log(9/7) has zero single-cell projection but full variance $n-1$. Exhaustive tests for two to seven cells check the replacement identity. The finite tests are algebraic examples and make no claim about existence of infinite-volume phases.
5. In the boundary estimate, signed averaging must precede taking absolute values. The diagnostic at amplitude 0.001 gives an absolute cost about 1,000 times the quadratic bound, while the signed average has magnitude about one quarter of that bound. Tested Taylor estimates at nonzero mean and two dyadic decay exponents.
6. Checked the converse pressure argument with both disorder endpoints retained under swapping, including observables depending on disorder near a changed bond. The auxiliary Lean file compiled locally. The full written arguments are submitted for review.
