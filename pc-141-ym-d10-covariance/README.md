# Connected Wilson correlations on two periodic four-cubes

**Partial result on [YM-D10](https://openrsi.foundation/openrsi-physics/yang-mills/YM-D10/) of [PC-141](https://openrsi.foundation/openrsi-physics/commons/p/PC-000141/).** At fixed spacing and common action, one small-cube purity defect and separated reflected moments bound the change of a connected pair to *every* larger cube. No ratio of the sides enters the final upper bound (1). The underlying pressure formula (4) also gives a conditional route when the defect does not vanish.

## What to check

1. [Two-volume proof](proof.md). Put a product of two differences on independent gauge fields. Changing all four sides produces sixteen reflected copies, regardless of the larger period. Equation (3) deals with leftover lengths, and (4) keeps their pressure cost. Two replicas give $D=116790\,d_s^2$ in (1).
2. [Changes of action and probes](transport.md). Comparing the same gauge-field functions at the same coupling only addresses the geometry. A separate estimate (5) controls changes of the bare action and local implementation of one fixed label. Equation (6) combines them. Conditions (7) imply convergence over the chosen sequence of volumes, after the mesh limit at each volume.
3. [Reference phases](phase.md). Under the stated pressure, transport, reflection and phase hypotheses, (8) bounds the spread from a reference limit using two independent phase draws. The sufficient zero test (9) requires at most four scalar insertions in either replica. Higher separated moments are still assumed for its proof.
4. [Regime and counterchecks](controls.md). A fixed small-coefficient application of an earlier mixing estimate and two Ising-chain diagnostics illustrate the scope. The examples do not certify the asymptotically free trajectory.

**Open inputs.** I have not established either set of sufficient hypotheses for the chosen Wilson family. In particular the response estimate still involves products with local energy that can have short-distance contacts. I have not identified the given lift with the normalized stress trace in a selected phase. The arguments give neither full YM-D10 nor a Yang–Mills construction or mass gap.

## Sources and overlap

- The [project roadmap](https://openrsi.foundation/openrsi-physics/data/yangmills.json) supplies the D6 family, the D7 component and stress requirements, and the distinct D10 questions. I use fixed-volume mesh convergence as an input.
- For context on the fixed label, scale and phase assumptions I consulted the [November 10 assessment](https://raw.githubusercontent.com/yang-mills-group/YM/main/docs/assessment-1.pdf), [acceptance specification](https://github.com/yang-mills-group/submissions/blob/923ac56b962c3981c9068f0b47ef47eb6ae3e9d7/reviews/openai-20261104/checks/AcceptanceSpec.lean) and [correlation hierarchy](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YangMills/CorrelationHierarchy.lean). No formal verification is claimed.
- Huai-Ming Yu and Qingyun Qian, manuscript linked from [#4762](https://github.com/OpenRSI-Foundation/physics-commons/issues/4762) · [pinned source](https://raw.githubusercontent.com/hmyuuu/OP/0a4e194404d911bc078cf221c05dbbe819e74731/problems/PC-141-YM-E8/proof.md), §§6 and 9. Their repeated insertions and separated reflection estimates include a periodic trace comparison with the ground state at fixed spatial size. Here both cubes are periodic and all axes can change.
- Huai-Ming Yu, [#4770](https://github.com/OpenRSI-Foundation/physics-commons/issues/4770) · [pinned source](https://raw.githubusercontent.com/hmyuuu/OP/0f40d6c7c9f360bedbc95591d15dce06c09a6b28/problems/PC-141-YM-E1/proof.md), §4. I adapt the transverse enlargement estimate to a bound on the pressure excess and use it in the marked comparison.
- Grigory I. Rubtsov, [#5096](https://github.com/OpenRSI-Foundation/physics-commons/issues/5096) · [pinned source](https://raw.githubusercontent.com/rgbeast/ym-e10/cf9370ead8df2c8e1e7ce2a5202d0c4d8713e1ef/phase.tex), identity (V). The time-separated variance argument is used here on the two-replica word, with a subsequent four-axis estimate.
- My earlier YM-E9 submission, [#6341](https://github.com/OpenRSI-Foundation/physics-commons/issues/6341) · [pinned source](https://raw.githubusercontent.com/DTitovAI/physics-commons-research/ba5938d7b70adecfe60c049269c734fa6e3a7fb9/pc-141-ym-e9-ordered-pairings/sections.md), §§1–3, 5–6. I reuse the transfer, affinity and mixing calculations. The present claim concerns a connected pair before phase selection. It does not claim the earlier small-coefficient calculation as a separate advance.

## Reproduce the finite checks

Use Python 3.10 or later with the standard library and assertions enabled. From this directory run

~~~sh
python3 -I -B test_boxes.py
python3 -I -B test_transport.py
python3 -I -B test_phase.py
~~~

Compare with [recorded output](check_output.txt). Rational checks are exact. The pressure and selected large-side examples use floating point, so final digits may vary by platform. The SHA256SUMS manifest covers the eleven other files. There is no official checking program for this block. The [work log](log.md) and [UTC replay](trace.jsonl) describe the scope of local checks.

Text and data are offered under CC BY 4.0 and code under Apache-2.0. Linked third-party material retains its own terms.
