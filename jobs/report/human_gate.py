"""Admission and exact count validation for one human scaling configuration."""
import argparse
import csv
import json
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "spgemm"))
from metrics import fields
from project_epochs import project

GIB = 1 << 30


def log(directory):
    return (directory / "merge.err").read_text().splitlines()


def declared_config(directory):
    return dict(line.split("=", 1) for line in (directory / "configuration").read_text().splitlines())


def placement(directory, nodes):
    rows = [line.split() for line in (directory / "placement").read_text().splitlines()]
    ranks = {int(r[0]): r[1] for r in rows}
    if set(ranks) != set(range(8 * nodes)) or len(rows) != len(ranks):
        raise ValueError("incorrect rank coverage")
    hosts = [ranks[r] for r in range(8 * nodes)]
    if len(set(hosts)) != nodes or any(len(set(hosts[r:r+8])) != 1 for r in range(0, len(hosts), 8)):
        raise ValueError("expected eight consecutive ranks per host")
    return ranks


def check(plan, census, frequency, nodes, budget, ceiling, run=None):
    if run and not (plan / "PLAN-PASS").is_file():
        raise ValueError("preflight has no PLAN-PASS marker")
    conf = declared_config(plan)
    if int(conf["PGA_FREQ"]) != frequency or int(conf["PGA_SEED_EPOCH_BYTES"]) != budget:
        raise ValueError("preflight configuration does not match")
    ranks = placement(plan, nodes)
    census_log = census.read_text().splitlines()
    expected, = fields(census_log, "[feasibility]")
    census_freq = [line for line in census_log if line.startswith("[merge] FREQ=")]
    if census_freq != [f"[merge] FREQ={frequency}"]:
        raise ValueError("census frequency differs")
    rank_seeds = {int(p["rank"]): int(p["seeds"]) for p in fields(census_log, "[producer]")}
    if set(rank_seeds) != set(ranks) or sum(rank_seeds.values()) != int(expected["seeds"]):
        raise ValueError("incomplete census producer counts")
    if frequency == 100 and int(expected["seeds"]) != 893784806949:
        raise ValueError("human f100 census disagrees with saved validated total")

    records = log(plan)
    config, = fields(records, "[bounded]")
    nepoch = int(config["epochs"])
    if (int(config["producer_limit"]) != budget or int(config["tasks"]) != int(expected["tasks"])
            or int(config["max_anchor_visits"]) > 8):
        raise ValueError("unexpected plan budget, task count or replay bound")
    sizes = {}
    bounds = None
    by_node = defaultdict(int)
    for rank, host in ranks.items():
        with (plan / f"epoch-bytes.rank{rank}.tsv").open() as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        current = [(int(row["first_task"]), int(row["end_task"])) for row in rows]
        actual = [int(row["local_bytes"]) for row in rows]
        if (len(current) != nepoch or not nepoch or current[0][0] != 0 or
                current[-1][1] != int(expected["tasks"]) or
                any(lo >= hi or (i and lo != current[i-1][1]) for i, (lo, hi) in enumerate(current)) or
                (bounds is not None and current != bounds)):
            raise ValueError(f"inconsistent epoch coverage for rank {rank}")
        if min(actual) < 0 or max(actual) > budget or sum(actual) != rank_seeds[rank] * int(expected["seed_width"]):
            raise ValueError(f"producer sizes disagree on rank {rank}")
        sizes[rank] = actual
        bounds = current
        for i, value in enumerate(actual):
            by_node[host, i] += value
    peak = max(float(p["peak_gb"]) / 1.048576 for p in fields(records, "[mem-node]") if p["stage"] == "run_peak")
    model = project(census, budget, emit=False, node_counts=(nodes,))[nodes]
    if max(peak, model) * 1024 + 32 * 1024 > ceiling:
        raise ValueError(f"insufficient headroom: plan {peak:.2f}, model {model:.2f}, ceiling {ceiling} MiB")
    print(json.dumps(dict(epochs=nepoch, plan_peak_gib=peak, model_gib=model,
                          max_node_producer_gib=max(by_node.values()) / GIB,
                          worker_bytes=int(expected["max_item_bytes"]), seeds=int(expected["seeds"]),
                          census=str(census), nodes=nodes, ranks=len(ranks), frequency=frequency,
                          producer_budget=budget)))
    if run is None:
        return
    placement(run, nodes)
    actual = log(run)
    settings, = fields(actual, "[bounded]")
    for key in ("epochs", "tasks", "producer_limit", "max_anchor_visits"):
        if settings[key] != config[key]:
            raise ValueError(f"runtime plan changed: {key}")
    pieces = defaultdict(list)
    for row in fields(actual, "[seed-fill]"):
        pieces[int(row["rank"])].append(int(row["seeds"]) * int(expected["seed_width"]))
    if pieces != sizes:
        raise ValueError("per-rank epoch bytes differ")
    plans = fields(actual, "[align] giants=")
    workers = fields(actual, "[align] rank ")
    if len(plans) != nepoch or len(workers) != len(ranks) * nepoch:
        raise ValueError("incomplete queue or worker epoch coverage")
    for group, key, ref in ((plans, "giants", "giants"), (plans, "blocks", "blocks"),
                            (plans, "queue_items", "items"), (workers, "items", "items"),
                            (workers, "fetched_bytes", "fetch_bytes"), (workers, "local_seeds", "seeds")):
        if sum(int(row[key]) for row in group) != int(expected[ref]):
            raise ValueError(f"queue metric differs: {key}")
    if max(int(row["max_item_bytes"]) for row in workers) != int(expected["max_item_bytes"]):
        raise ValueError("largest halo-expanded item differs")
    print("PASS", expected)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("plan", type=Path)
    p.add_argument("census", type=Path)
    p.add_argument("frequency", type=int, choices=(50, 100))
    p.add_argument("nodes", type=int)
    p.add_argument("budget", type=int)
    p.add_argument("ceiling", type=int)
    p.add_argument("--run", type=Path)
    a = p.parse_args()
    check(a.plan, a.census, a.frequency, a.nodes, a.budget, a.ceiling, a.run)
