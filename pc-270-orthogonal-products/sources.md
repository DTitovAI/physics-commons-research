# Inputs, comparisons and limits

## Direct predecessor

Huai-Ming Yu, [Physics Commons #10876](https://github.com/OpenRSI-Foundation/physics-commons/issues/10876), *Absolute separability with a repeated largest eigenvalue*. The [catalogue version](https://github.com/hmyuuu/OP/blob/68ccf71350ade2f512e9e26698190a38c883e54b/problems/PC-270/proof.md) and the [version linked from the issue](https://github.com/hmyuuu/OP/blob/80d87e8ce0a4979fad283d853683d574389a5cc5/problems/PC-270/proof.md) have identical proof files, SHA-256
~~~text
8950a69805201f09beb2102296528f2d2d78b933ceba5861f3c7e129585271bf
~~~

Yu's Theorem 1 gives the dimension reduction. Theorem 2 and §§2–3 give the exterior-square inequality and its centered version. Yu credits Peng's two-copy compression method. Section 4 supplies the division into negative columns and the two positive-definiteness tests. The restriction on witnesses with a large negative eigenvalue in Yu's Theorem 4 is separate from our conditional test.

The change here is the construction of an orthogonal product list through successive choices of rows in an orthogonal complement. This gives the partial sum constraint in §2 of [proof.md](proof.md) and reduces the denominator in the squared-tail estimate from 15 to 9. For an arbitrary $k$-plane we give a lower bound on the number of orthogonal products in its complement. We make no optimality claim for that count. [The companion calculation](defects.md) retains the two marginal squares in Yu's two-copy estimate. The quantitative result does not require a hypothesis about either marginal.

## Scope of the comparison

- [PC-270](https://openrsi.foundation/openrsi-physics/#commons/p/PC-270) and the [official task package](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/9109ff33bb3e8ef87269d0188ba0075fe0f8a097/tasks/PC-000270). This is a partial result on a specific family in the founding catalogue. The package asks for a comparison with subsequent work and imposes no source date restriction.
- [Arunachalam, Johnston and Russo](https://arxiv.org/abs/1405.5853) and [Tran](https://arxiv.org/abs/2611.01492) give background on the global question. See also [the Vienna problem page](https://oqp.iqoqi.oeaw.ac.at/separability-from-spectrum/) and [Problem 15 in the 2005 collection](https://arxiv.org/abs/quant-ph/0504166).
- [Open Quantum Problems E19](https://open-quantum-problems.vercel.app/p/E19) was used as a guide to recent work. Three raised values and three lowered values are different spectral families in general. Two-qutrit results concern one fixed dimension. Qian's [#10993](https://github.com/OpenRSI-Foundation/physics-commons/issues/10993) treats two arbitrary deficits. The present comparison is specifically with the explicit all-dimension bound for three equal deficits in #10876. No exhaustive priority claim is made.
- This question arose while comparing results related to [OpenPhysics-Bench, problem 70](https://openrsi.foundation/openrsi-physics/tasks/frontier-appt-separability/) (OpenRSI Foundation, 2026). The present argument uses subsequent community work. It is a separate PC-270 follow-up and carries no claim under the earlier benchmark's source cutoff. The problem-70 discussion of two-qutrit projectors is not used as a theorem here.
