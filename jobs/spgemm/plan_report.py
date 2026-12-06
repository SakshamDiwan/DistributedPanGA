"""Summarize measured node interval peaks and predicted concurrent epoch payloads."""
import argparse
import json
from collections import defaultdict
from pathlib import Path
from statistics import median
from metrics import fields


def summarize(path, group_sizes=()):
    if not (path/"PASS").is_file(): raise ValueError("preflight did not pass")
    lines=(path/"merge.err").read_text().splitlines()
    config,=fields(lines,"[bounded]")
    ranks={int(r):h for r,h in (line.split() for line in (path/"ranks").read_text().splitlines())}
    epochs = int(config["epochs"])
    producer_bytes = {}
    boundaries = None
    for rank in ranks:
        rows = [tuple(map(int, line.split())) for line in
                (path / f"epoch-bytes.rank{rank}.tsv").read_text().splitlines()[1:]]
        ranges = [row[:3] for row in rows]
        if [r[0] for r in ranges] != list(range(epochs)) or (
                boundaries is not None and ranges != boundaries):
            raise ValueError(f"inconsistent epoch boundaries on rank {rank}")
        boundaries = ranges
        producer_bytes[rank] = [row[3] for row in rows]

    def peaks(group):
        node_bytes = defaultdict(int)
        rank_max = {}
        for rank, sizes in producer_bytes.items():
            groups = [sum(sizes[start:start+group]) for start in range(0, epochs, group)]
            rank_max[rank] = max(groups)
            for index, size in enumerate(groups):
                node_bytes[ranks[rank], index] += size
        return list(rank_max.values()), max(node_bytes.values())

    rank_peak, node_peak = peaks(1)
    maxima = [size / (1 << 20) for size in rank_peak]
    phases=defaultdict(float); marker=defaultdict(dict)
    for m in fields(lines,"[mem-node]"):
        phases[m["stage"]]=max(phases[m["stage"]],float(m["peak_gb"])/1.048576)
        marker[m["host"]][m["stage"]]=m
    histogram_increase=max((float(row["epoch_histogram"]["peak_gb"])-float(row["epoch_index"]["used_gb"]))/1.048576 for row in marker.values())
    report = dict(epochs=epochs,max_fill_visits=int(config["max_anchor_visits"]),
                planned_rank_peak_mib=[round(v,3) for v in (min(maxima),median(maxima),max(maxima))],
                max_node_epoch_gib=round(node_peak/(1<<30),3),
                sampled_node_gib={k:round(v,3) for k,v in phases.items()},
                histogram_above_index_gib=round(histogram_increase,3))

    if group_sizes:
        candidates = []
        for group in group_sizes:
            rank_peak, node_peak = peaks(group)
            candidates.append(dict(adjacent_epochs=group, merged_epochs=(epochs+group-1)//group,
                                   max_rank_producer_gib=round(max(rank_peak)/(1 << 30), 3),
                                   max_node_producer_gib=round(node_peak/(1 << 30), 3)))
        report["adjacent_epoch_producer_payload_estimates"] = candidates
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("preflight", type=Path)
    parser.add_argument("--group", type=int, nargs="+", default=[],
                        help="model joining this many consecutive epochs")
    args = parser.parse_args()
    if any(group < 1 for group in args.group):
        parser.error("group sizes must be positive")
    print(json.dumps(summarize(args.preflight, args.group), indent=2))
