# Excluding all blocks of at most nine Strange inputs

Denis Titov · Independent researcher

**Source disclosure.** The exploratory phase used an external enumerator table forbidden by the [Problem 100 rules](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-qutrit-strange-distill/blob/main/task/task.md). This is disclosed in the [source history](sources.md). The proof and its offline verification below require no external table. The development session itself was not source-isolated. Review is requested only as a mathematical follow-up, subject to the project's eligibility decision.

For noise at least one third, a block using at most nine independent depolarized Strange qutrits has output Strange fidelity at most $7/9$ even after conditioning on success. This covers every stabilizer code in the size range, every syndrome and every Clifford output alignment. Equality is attained by forwarding an input. The [proof](proof.md) treats repeated rounds on independent twirled outputs. It leaves the search at lengths ten through thirty open.

## Offline verification from scratch

Use a Unix shell, a C++17 compiler supporting unsigned 128-bit integers and the integer population-count intrinsic (tested with Clang), and Python 3 for the auxiliary checks. Reserve at least one GiB of working memory and one GiB of temporary disk. No network access or input data is required. From this directory run

~~~sh
JOBS=8 sh reproduce.sh
python3 -IB golay.py
python3 -IB replay.py
~~~

1. [generate.cpp](generate.cpp) enumerates all extensions from the empty graph, checking a local map for every covered index. Output rows consist of the number of sites and the strict upper triangle of the adjacency matrix in row order. [cover.txt](cover.txt) records extension counts, retained counts and connected counts. The generator includes disconnected parents.
2. [sweep.cpp](sweep.cpp) uses an integer transform over all characters and all output sites of each emitted graph. [checks.txt](checks.txt) lists the number of sites, connected representatives tested, representatives with zero minimum and minimum of equation (1). The number of input qutrits is one less than the number of sites.
3. [direct.cpp](direct.cpp) checks 325 selected graph-state overlaps in the computational basis. See [sample.txt](sample.txt). The [shell script](reproduce.sh) compares all three outputs and removes only its temporary files.
4. [golay.py](golay.py) checks the reference fixed point from Prakash's main article using rational arithmetic. This comparison is separate from the nine-input theorem.
5. [replay.py](replay.py) checks final file snapshots within the [selected development record](actions.jsonl). See the [log](log.md) for the unsuccessful approach, the exploratory use of outside data and the replacement proof.

These checks establish a candidate mathematical obstruction. No new distiller, official score or independent endorsement is claimed.
