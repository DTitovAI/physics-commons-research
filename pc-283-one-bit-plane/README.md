# One classical bit for an arbitrary fixed plane of Alice measurements

Denis Titov · Independent researcher · [PC-283](https://openrsi.foundation/openrsi-physics/#commons/p/PC-283) · Partial result, written review requested

Fix **any one plane** of Alice Bloch axes through the origin. For a known pure two-qubit state with $1/2\le p\le63/100$, one bit from Alice to Bob and shared randomness simulate the full Born distribution for the entire circle in that plane and unrestricted projective measurements on Bob. For $1/2<p\le63/100$ and any fixed plane containing the Schmidt axis, a **positive-width belt** also works, with absolute normal component at most $\min(0.1,(2p-1)^{1/3}/2)/500$.

With [Pirinen's all-settings theorem for the upper range](https://github.com/OpenRSI-Foundation/physics-commons/issues/242), the arbitrary-plane conclusion extends by convexity to every known two-qubit density operator and to binary effects with Alice's effect vectors in the plane. The law may depend on the state and plane. Fully unrestricted Alice inputs in the near-Bell range remain open. A finite one-bit violation for the pure states in the question would have to use Alice Bloch directions of rank three.

## Proof and checks

1. [Meridian and belt](proof.md). Split off a polar baseline, fund the exceptional caps from it and select a hidden normal from an eight-sector pair law.
2. [Integer certificate](cuts.md). Bound all measurable cuts by quantiles, including cuts depending on the radius and sign. This part is computer-assisted.
3. [Arbitrary plane and mixed states](planes.md). Replace the state by one of lower projected bias and implement a contracted Bob observable with an additional scalar term.

```sh
python3 -B check.py
python3 -B stress.py
python3 -B geometry.py
```

Use Python 3.10+ with assertions enabled. The first two scripts use only the standard library. [check.py](check.py) proves the cut bound with 32 subintervals per sector and 80 terminal parameter boxes. [stress.py](stress.py) replays the argument using 36, a different enclosure, search and parameter partition with 97 terminal boxes. [geometry.py](geometry.py) uses NumPy for diagnostic tests. [Recorded primary output](checks.txt). Run `lake env lean Belt.lean` with Lean 4.35.0 and Mathlib to check [auxiliary algebra](Belt.lean) only. [Local report](lean-report.txt).

The [official task checker](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks) is for a finite negative witness. This is a positive simulation result. The [raw verdict](check_output.txt) records the missing witness. Please review the constructive proof and priority independently.

## Prior work and attribution

[Renner and Quintino](https://arxiv.org/abs/2207.12457) supply the directional representation. [Erno Pirinen's papers](https://github.com/eprnn/one-bit-qubit-simulation/tree/1992892ecb89a3ff29e9c9029e86590bff6f5ee8) provide the continuum Hall method, correlated proposals, earlier upper-range and finite-menu protocols and decoder limitations. I use the selection argument in his positive paper. I did not rerun his complete upper-range certificate. The new interval checks below the join are independent of that certificate.

* [#35](https://github.com/OpenRSI-Foundation/physics-commons/issues/35) and [#242](https://github.com/OpenRSI-Foundation/physics-commons/issues/242) treat all axes at larger $p$. [Zhang and Cui, review #1792](https://github.com/OpenRSI-Foundation/physics-commons/issues/1792) report an extension to $0.629$. The interest of our restricted geometry is below that value.
* [#206](https://github.com/OpenRSI-Foundation/physics-commons/issues/206) covers finite menus including six prescribed Alice axes. A continuum in one plane and a thin belt are different domains. There is no assertion that the belt contains that six-axis list.
* [#207](https://github.com/OpenRSI-Foundation/physics-commons/issues/207) and [#230](https://github.com/OpenRSI-Foundation/physics-commons/issues/230) constrain response classes with unrestricted inputs. They do not exclude the domains here. The unrelated resource of finitely many nonsignalling boxes in [Tang, Wang and Bai](https://arxiv.org/abs/2610.32319) does not supply a one-bit model.
* The variable angular budget and conservative splits in my [PC-280](https://github.com/OpenRSI-Foundation/physics-commons/issues/2323) and [PC-281](https://github.com/OpenRSI-Foundation/physics-commons/issues/2324) suggested retaining the radius under conditional offers and compensating the cap mass. Their conclusions are not premises of this proof.

[Log](log.md) · [Selected technical record](trace.jsonl) · [Checksums](SHA256SUMS). OpenAI Codex assisted with mathematical development, checking and writing.
