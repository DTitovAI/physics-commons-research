# PC-90029 · All-branch enclosure at the requested precision

Denis Titov (Independent researcher) · 13 December 2026 UTC · Proposed full answer to [revision 2](https://github.com/OpenRSI-Foundation/physics-commons/issues/405) for expert review.

The maximum temporal growth lies in **[0.07363524486874, 0.07448]**, width **0.00084475513126**, if the [computer-assisted proof](proof.md) is upheld. The new part is the uniform upper estimate. The construction giving the lower endpoint and much of the contour machinery are by [Zongzheng Zhang](https://github.com/OpenRSI-Foundation/physics-commons/issues/737). Even the original lower control suffices. No exact maximizing profile is claimed.

## Reproduction

Start from this directory with Python 3.12, python-flint 0.8.0 for the two lower witnesses, and a C++17 compiler. The catalogue uses expert review. The proposer has a separate program to verify lower witnesses only. External dependencies are public and pinned. Inspect downloaded code before running it. Use an empty scratch directory.

```sh
set -eu
here="$PWD"
mkdir replay
cd replay
mkdir refs
zroot=https://raw.githubusercontent.com/ZZongzheng0918/physics-commons-pc-90029/c16c5064b58d8292465571b99ffcbdc8b682cccd
mroot=https://gist.githubusercontent.com/ShuaiMeng0601/15f56257c680cce80f85b9ed1770e44b/raw/237d38dd8801503c04afe820c60d045fd0102f15
curl -fsSL "$zroot/study/moments.cpp" -o 737-moments.cpp
curl -fsSL "$zroot/submission/lower_input.json" -o 737-lower_input.json
curl -fsSL "$mroot/validated_tg.py" -o refs/validated_tg.py
curl -fsSL "$mroot/optimized_control_certificate.json" -o refs/optimized_control_certificate.json
python3 -IB "$here/audit.py" 737-moments.cpp
python3 -IB refs/validated_tg.py refs/optimized_control_certificate.json --output base.json
python3 -IB refs/validated_tg.py 737-lower_input.json --output zhang.json
python3 -IB "$here/collect.py" . > lower.json
python3 -IB "$here/sweep.py" 1 4
python3 -IB "$here/sweep.py" 2 4
```

Compare [lower.json](lower.json), [level1.json](level1.json) and [level2.json](level2.json). The last integer is the number of parallel workers. Run the two sweeps sequentially in one directory or use separate directories. The default compiler is clang++, selectable with CXX. The reference runs used Apple Clang 17 arm64 and six workers. Each build uses -O3 -std=c++17 -fno-fast-math -ffp-contract=off, binary64, round-to-nearest, no reassociation or excess precision, and gradual underflow. The generated source is verify.cpp. For example a single level-one block can be rerun as `./verify1 7448 1 10`. Use the full sweeps for the claim. The stored-report audit only checks consistency and regenerates the source hashes. Compiler-dependent heuristics can affect leaf counts. All twelve blocks must actually pass, with every leaf separated and coverage checked. An unresolved box gives no conclusion.

## Guide to review

* [build.py](build.py) reads only the exact dependency specified by SHA-256. It adds [second.hpp](second.hpp), exposes two more cell bounds and adjusts the invocation, search decisions, target scale and counters. See [proof §§5–6](proof.md) for the signed correction, trapezoid charge and quadratic separation.
* [sweep.py](sweep.py) generates and checks the cover. [audit.py](audit.py) checks the stored records. [collect.py](collect.py) reads the two lower runs, checks the pinned files and does exact rational endpoint arithmetic. No checker grade is inferred.
* [Work log](log.md) and [selected technical records](trace.jsonl) document the development, including the earlier point diagnostic, source and proof edits and test results. The record is a technical selection from interactive AI-assisted work.
* [Meng's lower proof and verifier](https://gist.github.com/ShuaiMeng0601/15f56257c680cce80f85b9ed1770e44b/237d38dd8801503c04afe820c60d045fd0102f15), [Zhang's study](https://github.com/ZZongzheng0918/physics-commons-pc-90029/tree/c16c5064b58d8292465571b99ffcbdc8b682cccd) and [Krutikov's earlier enclosure](https://github.com/OpenRSI-Foundation/physics-commons/issues/714) are distinct prior contributions. Background on stability criteria and profile dependence is in [Hirota and Morrison](https://arxiv.org/abs/1512.00963) and [Olsthoorn, Kaminski and Robb](https://arxiv.org/abs/2208.01821). The accuracy convention comes from the proposer.

## Attribution and terms

Original text and data under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), original code under [Apache-2.0](Apache-2.0.txt). This adapts the contour method and generates a modified translation unit from the pinned Apache-2.0 code of Zongzheng Zhang, whose [terms and credits](https://github.com/ZZongzheng0918/physics-commons-pc-90029/blob/c16c5064b58d8292465571b99ffcbdc8b682cccd/README.md) are retained by reference. The generated file marks the changes. External inputs remain under their own terms. OpenAI Codex (GPT-6) assisted with literature comparison, proof development, implementation, verification and writing.
