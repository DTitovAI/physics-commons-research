# PC-91423 · Two stops in low-barrier motion of a cubic crystal

Denis Titov · partial result

I obtain C_* > 1 + 2(1 − 1/√2)/3 = 1.1952621458… . The endpoint is exact for the relaxation that charges transport to and from the half-exit shapes. An earlier stop proves a strict extra cost for actual paths. The upper bound 2 − 1/√2 and the question of the exact constant remain.

A two-sided ramp handles a shared transverse face. A clipped diagonal potential corrects nearly opposite axial corners. A second stop and two different dual potentials force an additional cost.

[Proposal #14089](https://github.com/OpenRSI-Foundation/physics-commons/issues/14089) and [Zhang and Cui](https://github.com/DelicateNorman/crystal-hop-budget/blob/b701f5781493ba559a432bf25f5183142248f7dc/proof.pdf) give the barrier, half-exit geometry and the interval [1 + 1/(4√2), 2 − 1/√2]. I refine the geometry near half exit and use a different potential before and after a second stop.

## Verification

Read the [proof](proof.md) and run the following in this directory.

```sh
python3 -B check.py
```

Python 3.9 or later, standard library, assertions enabled. The script checks exact rational margins in §2 and neighboring slopes on three finite grids. The grid checks are diagnostics. Strictness and the asymptotic geometry use the analytic proof. See [expected output](check.txt). No official checking program is listed.

[Work log and sources](log.md) · [Selected technical record](trace.jsonl) · [File hashes](SHA256SUMS)

Text and data under CC BY 4.0. Code under Apache-2.0.
