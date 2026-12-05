"""Verify the replay counters, frontier hashes, shard partition, and chart counts.

The first argument is the extracted Marshall v1.0.1 release. The second is the
directory holding the replay reports named 38a.json, 38b.json, 38s0.json, ... .
If 38a was split at the pilot stop, place its initial report in 38-pilot.json.
The check compares every branch disposition to the appropriate archived log.
"""
import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np
from flint import arb, ctx


COUNTERS = ("processed", "infeasible", "first", "second", "dual", "chart", "split", "stuck")


def require(condition, description):
    if not condition:
        raise ValueError(description)


def load(path):
    return json.loads(path.read_text())


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def validate_forest(row, number_of_roots):
    counts = [row[field] for field in COUNTERS]
    require(all(type(value) is int and value >= 0 for value in counts), "Invalid node count")
    require(row["processed"] == sum(counts[1:]), "Branch dispositions do not add up")
    require(number_of_roots + 2 * row["split"] - row["processed"] == row["open"],
            "Root, split and frontier counts disagree")
    require(row["stuck"] == 0, "Unresolved small box")


def compare_log(path, counts):
    historical = json.loads(path.read_text().splitlines()[-1])
    fields = (*COUNTERS, "open", "done")
    diff = {key: [counts[key], historical[key]] for key in fields if counts[key] != historical[key]}
    require(not diff, f"Primitive counts disagree with {path.name}: {diff}")


def sharp_three_center_diameter():
    """Check the attaining triangle using exact turns for all 42 vertex projections."""
    ctx.prec = 192
    half = Fraction(1, 2)
    def angle_distance(a, b):
        x = (a-b) % 1
        return min(x, 1-x)

    headings = [Fraction(i, 3) for i in range(3)]
    vertices = [[angle-Fraction(1, 14)+Fraction(k, 7) for k in range(7)]
                for angle in headings]
    contacts = []
    for i, angle in enumerate(headings):
        j = (i+1) % 3
        first = [angle_distance(v, angle) for v in vertices[i]]
        second = [angle_distance(v, angle+half) for v in vertices[j]]
        require(min(first)==Fraction(1,14) and first.count(min(first))==2,
                "The outgoing support must be a heptagon side")
        require(min(second)==Fraction(1,21) and second.count(min(second))==1,
                "The opposing support must be a unique vertex")
        contacts.append({"from":i,"to":j,"edge_direction_turns":str(angle),
                         "side_vertices":[k for k, a in enumerate(first) if a==min(first)],
                         "opposing_vertex":second.index(min(second))})
    # At equality each center segment is normal to a polygon side at one end.
    # Enumerate the eight choices of which end supplies the side, in exact turns.
    cycles = []
    for use_end in product((0,1), repeat=3):
        orientations = [set() for _ in headings]
        for i, end in enumerate(use_end):
            particle = (i+end) % 3
            outward = headings[i] + end*half
            orientations[particle].add((outward-Fraction(1,14)) % Fraction(1,7))
        if all(len(angles)<=1 for angles in orientations):
            require(all(orientations), "A compatible assignment must fix all three orientations")
            values = sorted(next(iter(angles)) for angles in orientations)
            gaps = [values[1]-values[0],values[2]-values[1],
                    Fraction(1,7)+values[0]-values[2]]
            require(gaps==[Fraction(1,21)]*3, "Equality orientations")
            cycles.append(list(use_end))
    require(cycles==[[0,0,0],[1,1,1]], "Equality requires a directed cycle")
    h = arb.pi()/7
    d = h.cos()+(2*h/3).cos()
    require(d>arb("1.8565416736885598") and d<arb("1.8565416736885600"),
            "Sharp center diameter")
    require((2*h/3).sin()<h.sin(),"Contact lies inside the supporting edge")
    return {"sharp_diameter":"cos(pi/7) + cos(2*pi/21)","circumradius":1,
            "value_enclosure":str(d),"contacts":contacts,"vertex_projections":42,
            "side_assignments_examined":8,"compatible_side_assignments":cycles}


def check_root_covers(data):
    """Inspect the input domain and mode in every deposited a1 root log."""
    ctx.prec = 192
    period = 2 * arb.pi() / 7
    u = (arb.pi() / 7).cos()
    require(arb(1.8019377358048) < 2*u and arb(2.548) < 2*arb(2).sqrt()*u,
            "Lower radial face misses the branch threshold")
    require(arb(1.2) < arb(2).sqrt()*u and arb(0.8) < u*u and 2*arb(3).sqrt() < arb(3.5),
            "Canonical height bounds")
    result = {}
    for mode, count in [("main", 54), ("obt", 45)]:
        intervals = []
        positive = []
        directory = data / f"sweep_{mode}_a1"
        lo_d, lo_y = (1.8019377358048, 1.2) if mode == "main" else (2.548, 0.8)
        for file in directory.glob("k*.log"):
            lines = file.read_text().splitlines()
            record = json.loads(lines[-1])
            lo, hi = record["region"]["lo"], record["region"]["hi"]
            require(lo[:3] == [lo_d, 0, lo_y] and hi[:3] == [4, 2, 3.5], file.name)
            require(lo[4:] == [-1e-12]*2 and hi[4:] == [0.8975979010266552]*2, file.name)
            require(arb(lo[4]) < 0 and arb(hi[4]) > period and record["target"] == 1.5326754446782214,
                    f"Free orientation or target in {file.name}")
            chart_on = any(line.startswith("env HEPT_CHARTS =") for line in lines)
            obt_on = any(line.startswith("env HEPT_OBT4 =") for line in lines)
            require(chart_on == (mode=="main") and obt_on == (mode=="obt"), f"Mode in {file.name}")
            require(lo[3] < hi[3], f"Reversed orientation in {file.name}")
            intervals.append((lo[3], hi[3], file.stem))
            if record.get("chart", 0):
                positive.append(file.stem)
        intervals.sort()
        require(len(intervals) == count and intervals[0][0] < 0 and arb(intervals[-1][1]) > period,
                f"Period endpoints in {mode}")
        for left, right in zip(intervals, intervals[1:]):
            require(left[1] == right[0], f"Unmatched closed interval boundary in {mode}")
        expected_positive = ["k39g", "k39h"] if mode == "main" else []
        require(sorted(positive) == expected_positive, f"Unexpected positive chart count in {mode}")
        result[mode] = {"root_logs": count, "shared_exact_interior_endpoints": count - 1,
                        "positive_chart_counts_in_logs": sorted(positive)}
    return result


def index_completed_roots(data, replayed_38):
    """Locate one complete binary tree record per orientation slice of the release."""
    entries = []
    for mode in ("main", "obt"):
        for initial in sorted((data / f"sweep_{mode}_a1").glob("k*.log")):
            lines = initial.read_text().splitlines()
            archived = json.loads(lines[-1])
            source = initial
            category = "deposited_a1"
            if mode=="main" and initial.stem=="k38":
                row = replayed_38
                category = "independent_root_to_six_shards"
                source = None
            else:
                if any(line.startswith("env HEPT_RESUME =") for line in lines):
                    candidate = data / f"sweep_{mode}_rp1" / initial.name
                    if candidate.exists():
                        source = candidate
                        category = "deposited_rp1"
                    else:
                        source = data / "replay_a1" / f"{mode}_{initial.name}"
                        category = "deposited_local_replay"
                text = source.read_text()
                require("env HEPT_RESUME =" not in text, f"Checkpoint instead of root in {source.name}")
                verdict = json.loads(text.splitlines()[-1])
                require(verdict["region"]==archived["region"] and verdict["target"]==archived["target"],
                        f"Mismatched root bounds in {source.name}")
                row = {**verdict, "chart":verdict.get("chart",0)}
            validate_forest(row, 1)
            require(row["done"] and not row["open"], f"Unfinished root {mode}/{initial.stem}")
            entries.append({"mode":mode,"slice":initial.stem,"category":category,
                            "source":str(source.relative_to(data)) if source else "this audit, slice 38",
                            "nodes":row["processed"]})
    kinds = Counter(e["category"] for e in entries)
    require(kinds=={"deposited_a1":91,"deposited_rp1":6,"deposited_local_replay":1,
                    "independent_root_to_six_shards":1}, "Root provenance count")
    return {"count":len(entries),"by_provenance":dict(kinds),
            "nodes_across_one_complete_record_per_root":sum(e["nodes"] for e in entries),
            "roots":entries}


def additional_control_counts(data, receipts):
    count = 0
    for mode, tag in (("main","6"), ("obt","31")):
        source = data / f"sweep_{mode}_a1" / f"k{tag}.log"
        earlier = json.loads(source.read_text().splitlines()[-1])
        doc = load(receipts / f"control-{mode}.json")
        require(doc["mode"]==mode and doc["root"]==tag and doc["start"]=="original root",
                "Unexpected control origin")
        require(doc["reference_sha256"]==digest(source) and doc["region"]==earlier["region"]
                and doc["target"]==earlier["target"], "Control region or reference")
        row = doc["sweep"]
        validate_forest(row, 1)
        require(doc["all_primitive_counts_match"] and row["done"] and row["open"]==row["chart"]==0,
                "Unfinished control")
        require(all(row[k]==earlier.get(k,0) for k in (*COUNTERS,"done","open")),
                "Control disposition mismatch")
        count += row["processed"]
    return count


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("release", type=Path)
    parser.add_argument("receipts", type=Path)
    args = parser.parse_args()
    data = args.release / "runs"
    first = data / "sweep_main_a1" / "open_38.npy"
    second = data / "sweep_main_a1r" / "open_38.npy"
    files = [second.parent / f"shard38_{i}.npy" for i in range(6)]
    second_stack = np.load(second, allow_pickle=False)
    partition = Counter()
    for path in files:
        stack = np.load(path, allow_pickle=False)
        require(stack.shape == (3330, 6, 2) and stack.dtype == second_stack.dtype, "Shard shape")
        partition.update(box.tobytes() for box in stack)
    require(partition == Counter(box.tobytes() for box in second_stack), "Shard partition")

    a = load(args.receipts / "38a.json")
    b = load(args.receipts / "38b.json")
    require(a["stage"] == "38a" and b["stage"] == "38b", "Unexpected frontier stage")
    for report, path in [(a, first), (b, second)]:
        require(report["archive_equal"] and report["archive_digest"] == report["output_digest"] == digest(path),
                f"Frontier mismatch at {report['stage']}")
    if a["processed_before"]:
        pilot = load(args.receipts / "38-pilot.json")
        require(pilot["start"] == "original root" and pilot["processed_before"] == 0, "Pilot origin")
        require(pilot["output_digest"] == a["start"], "Pilot handoff digest")
        head, tail = pilot["sweep"], a["sweep"]
        require(head["processed"] == a["processed_before"], "Pilot handoff count")
        validate_forest(head, 1)
        validate_forest(tail, head["open"])
        root_sweep = {**tail, **{key: head[key] + tail[key] for key in COUNTERS}}
    else:
        require(a["start"] == "original root", "First frontier root")
        root_sweep = a["sweep"]
    validate_forest(root_sweep, 1)
    require(a["processed_total"] == root_sweep["processed"] == 4603973, "First stop")
    require(b["start"] == digest(first) and b["processed_before"] == 0, "Second replay origin")
    validate_forest(b["sweep"], root_sweep["open"])
    require(b["sweep"]["processed"] == b["processed_total"] == 8049000, "Second stop")
    compare_log(first.parent / "k38.log", root_sweep)
    compare_log(second.parent / "k38_resume.log", b["sweep"])

    component_sweeps = [root_sweep, b["sweep"]]
    for i, path in enumerate(files):
        part = load(args.receipts / f"38s{i}.json")
        require(part["stage"] == f"38s{i}" and part["start"] == digest(path), "Wrong shard seed")
        require(part["processed_before"] == 0 and part["processed_total"] == part["sweep"]["processed"],
                "Wrong shard starting count")
        sweep = part["sweep"]
        validate_forest(sweep, 3330)
        require(sweep["done"] and sweep["open"] == 0, "Unclosed shard")
        compare_log(data / "sweep_main_a1s" / f"k38s{i}_resume.log", sweep)
        component_sweeps.append(sweep)
    full38 = {key: sum(item[key] for item in component_sweeps) for key in COUNTERS}
    full38.update(open=0, done=True)
    validate_forest(full38, 1)
    require(full38["chart"] == 0, "Unexpected chart pruning in slice 38")

    full = {"38": full38}
    for tag, published in [("39g", "sweep_main_rp1"), ("39h", "sweep_main_a1")]:
        report = load(args.receipts / f"{tag}.json")
        verdict = load(args.receipts / f"checked-{tag}.json")
        sweep = report["sweep"]
        require(report["stage"] == verdict["stage"] == tag and report["start"] == "original root",
                "Wrong chart slice or seed")
        validate_forest(sweep, 1)
        require(sweep["done"] and sweep["open"] == 0, "Unclosed chart sweep")
        require(report["chart_boxes"] == verdict["covered_exclusions"] == sweep["chart"],
                "Independent chart checks and tree disagree")
        compare_log(data / published / f"k{tag}.log", sweep)
        full[tag] = {key: sweep[key] for key in (*COUNTERS, "open", "done")}

    control_nodes = additional_control_counts(data, args.receipts)
    print(json.dumps({
        "main_slice_totals": full,
        "additional_main6_obt31_nodes": control_nodes,
        "processed_across_five_disjoint_roots": sum(row["processed"] for row in full.values())+control_nodes,
        "processed_across_three_disjoint_slices": sum(row["processed"] for row in full.values()),
        "frontier_sizes": [root_sweep["open"], b["sweep"]["open"]],
        "first_frontier_sha256": digest(first),
        "second_frontier_sha256": digest(second),
        "six_shards_each_of_size": 3330,
        "all_archived_disposition_counts_match": True,
        "verified_chart_removals": sum(row["chart"] for row in full.values()),
        "sharp_three_center_diameter": sharp_three_center_diameter(),
        "deposited_root_domain_covers": check_root_covers(data),
        "full_root_record_index": index_completed_roots(data, full38),
    }, indent=2))


if __name__ == "__main__":
    main()
