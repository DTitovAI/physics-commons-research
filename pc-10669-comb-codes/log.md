# Technical summary

The source question was read in the closing discussion of Lu, Fu and Liu. The comparison used the definitions and examples in Lu and Ding. The search targeted endpoint regularity and changes of generators.

The first construction used extra markers for edges. Replacing markers with a cubical CSS complex makes the obstruction visible on four-edge squares and retains growing distance for $k\ge2$. The counting argument was checked at the last dyadic level and across the cycle seam.

Finite checks construct the products, compute ranks over the binary field, test crossings against loops and check induced square connectivity after mixing generators. An initial test incorrectly required paired logical operators to commute. It was replaced by separate checks of stabilizer commutation and logical anticommutation. A sparse implementation gives the same outputs. The final code uses the standard Python library.

[Technical selection](trace.jsonl) contains retrieval metadata, selected search queries, construction notes, test and proof snapshots and runs in UTC. Some commands, edits and intermediate computations are omitted. Personal and local environment identifiers are removed from the selection. The analytic proof is self-contained.
