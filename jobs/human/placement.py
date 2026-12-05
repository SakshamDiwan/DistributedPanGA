"""Project full-job live sets from one successful product census at a fixed MPI size."""
import argparse
import csv
import json
from pathlib import Path

from compare_census import entries

GIB = 1 << 30


def indexed(log, tag, nranks):
    rows = list(entries(log, tag))
    ranks = {int(row["rank"]): row for row in rows}
    if len(rows) != nranks or set(ranks) != set(range(nranks)):
        raise ValueError(f"incomplete or duplicate {tag} records")
    return ranks


def project(log, nodes):
    result, = entries(log, "feasibility")
    r = {key: int(value) for key, value in result.items()}
    n = r["ranks"]
    if nodes <= 0 or n % nodes:
        raise ValueError("placement must divide the measured MPI size")
    prod = indexed(log, "producer", n)
    bands = indexed(log, "band-memory", n)
    if sum(int(row["bytes"]) for row in prod.values()) != r["producer_bytes"]:
        raise ValueError("producer total disagrees with collective count")
    if r["producer_bytes"] != r["seeds"] * r["seed_width"]:
        raise ValueError("wire width disagrees with collective count")
    startup = [float(x["peak_gb"]) for x in entries(log, "mem-node") if x["stage"] == "start"]
    os_bytes = int((max(startup) + 0.05) * 1e6 * 1024)
    genome = r["shared_genome_bytes"]
    worker = 3 * (r["max_item_bytes"] + 1) + r["max_sort_bytes"]
    # Replicated task, item, cursor and giant arrays. Deliberately retain
    # them together for this projection even where their lifetimes differ.
    planner = (128*r["tasks"] + 48*r["blocks"] + 160*r["items"] + 80*r["giants"])
    # Only the node grouping changes. Reject a log with cyclic or uneven
    # placement rather than silently labeling a regrouping as measured.
    hosts = [prod[i]["host"] for i in range(n)]
    measured_nodes = len(set(hosts))
    measured_rpn, extra = divmod(n, measured_nodes)
    if extra or any(len(set(hosts[i:i+measured_rpn])) != 1
                    for i in range(0, n, measured_rpn)):
        raise ValueError("census ranks did not use uniform contiguous node blocks")
    rpn = n // nodes
    rank_rows = []
    node_rows = []
    for i in range(n):
        p = prod[i]
        b = int(p["bytes"])
        local = int(bands[i]["local_records_bound"])
        owner = int(bands[i]["owner_records_bound"])
        cap = max(1 << 20, 1 << max(0, local-1).bit_length())
        largest = int(p["local_max_task"])
        temp = 8*largest + 4*min(1+(r["max_diagonal"] >> 6), 8*largest+64)
        band = max(24*cap+temp+12*cap, 24*(cap+local),
                   24*(local+owner)+2*GIB, 48*owner,
                   24*owner+r["seed_width"]*largest)
        # Fixed allowance for post-fill runtime/MPI in addition to measured
        # startup node usage, planner arrays, collective staging and payloads.
        runtime = GIB
        rank_rows.append(dict(rank=i, measured_host=p["host"], node=i//rpn, producer=b,
                              seeds=int(p["seeds"]), adapter=int(p["adapter"]),
                              factors=int(p["factors"]), task_piece=largest,
                              planner=planner, histogram=band, worker=worker,
                              fill=b+int(p["count_rss_kib"])*1024+planner+runtime,
                              plan=b+planner+runtime+band,
                              align=b+planner+runtime+worker,
                              file_align=planner+runtime+worker))
    for node in range(nodes):
        rows = rank_rows[node*rpn:(node+1)*rpn]
        def total(key):
            return sum(x[key] for x in rows)
        # Raw alignments are data dependent. Reserve 16 GiB/node for
        # chaining, group high-water buffers, redistribution and final cleanup.
        node_rows.append(dict(node=node, producer=total("producer"), fill=os_bytes+total("fill"),
                              plan=os_bytes+genome+total("plan"),
                              align=os_bytes+genome+total("align")+16*GIB,
                              file_align=os_bytes+genome+total("file_align")+16*GIB))
    return r, rank_rows, node_rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("log", type=Path)
    parser.add_argument("nodes", type=int)
    parser.add_argument("--tables", type=Path)
    parser.add_argument("--gate-mib", type=int, help="Slurm node ceiling; reserve another 16 GiB")
    args = parser.parse_args()
    result, ranks, nodes = project(args.log, args.nodes)
    if args.tables:
        args.tables.mkdir(parents=True, exist_ok=True)
        for key, rows in (("rank", ranks), ("node", nodes)):
            with (args.tables / f"{key}-{args.nodes}.csv").open("w") as out:
                writer = csv.DictWriter(out, fieldnames=rows[0])
                writer.writeheader()
                writer.writerows(rows)
    maxima = {key: max(row[key] for row in nodes) for key in nodes[0] if key != "node"}
    print(json.dumps(dict(census=result, nodes=args.nodes,
                          max_node_gib={k:round(v/GIB, 3) for k,v in maxima.items()})))
    peak = max(maxima["fill"], maxima["plan"], maxima["align"])
    if args.gate_mib and peak+16*GIB > args.gate_mib*(1 << 20):
        parser.exit(2, "placement exceeds memory budget with headroom\n")


if __name__ == "__main__":
    main()
