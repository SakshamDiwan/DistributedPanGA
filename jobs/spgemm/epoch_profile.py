"""Per-epoch queue imbalance, collective wall times, and sampled stage peaks."""
import re
import sys
from collections import defaultdict
from pathlib import Path
from statistics import mean

FIELDS = re.compile(r"(\w+)=([^\s,]+)")
WORK = ("claim_s", "locate_s", "fetch_s", "align_s")
PROFILE = ("pack_s", "size_exchange_s", "payload_exchange_s", "local_s", "pack_cpu_s", "local_cpu_s")


def summarize(path):
    queues = defaultdict(list)
    profiles = defaultdict(list)
    memory = {}
    with (path / "merge.err").open() as log:
        for line in log:
            if line.startswith("[align] rank "):
                rank = int(line.split()[2].rstrip(":"))
                queues[rank].append(dict(FIELDS.findall(line)))
            elif line.startswith("[cleanup-profile] "):
                row = dict(FIELDS.findall(line))
                profiles[int(row["rank"])].append(row)
            elif line.startswith("[mem-node] "):
                row = dict(FIELDS.findall(line))
                stage = row["stage"]
                memory[stage] = max(memory.get(stage, 0), float(row["peak_gb"]) / 1.048576)
    if not queues or 0 not in queues or set(queues) != set(range(len(queues))):
        raise ValueError(f"incomplete rank set in {path}")
    epochs = len(queues[0])
    if any(len(rows) != epochs for rows in queues.values()):
        raise ValueError(f"incomplete rank/epoch records in {path}")
    print(f"{path}: ranks={len(queues)} epochs={epochs}")
    # All ranks start queue service after collective publication. Proxy uses
    # their measured worker intervals; unlocks and uninstrumented gaps are excluded.
    work_mean = slowest = clean_mean = 0.0
    for group in zip(*queues.values()):
        work = [sum(float(row[k]) for k in WORK) for row in group]
        work_mean += mean(work)
        slowest += max(work)
        clean_mean += mean(float(row["clean_s"]) for row in group)
    print(f"sum_slowest_work_s={slowest:.2f} mean_work_s={work_mean:.2f} "
          f"mean_arrival_skew_proxy_s={slowest-work_mean:.2f} mean_clean_s={clean_mean:.2f}")
    if profiles:
        boundaries = [r["first_task"] for r in profiles[0]]
        if (set(profiles) != set(queues) or len(boundaries) != epochs or
                any([r["first_task"] for r in rows] != boundaries for rows in profiles.values())):
            raise ValueError(f"inconsistent cleanup profiles in {path}")
        for key in PROFILE:
            totals = [sum(float(r[key]) for r in rows) for rows in profiles.values()]
            print(f"{key}: mean={mean(totals):.3f} max={max(totals):.3f}")
        # These four cleanup allocations coexist while the owner joins its
        # final giant. Reserved capacity is distinct from resident memory.
        buffers = ("group_raw_capacity", "send_bytes", "recv_bytes", "joined_capacity")
        sizes = [sum(int(row[k]) for k in buffers)
                 for rows in profiles.values() for row in rows]
        print(f"max_rank_cleanup_payload_capacity_MiB={max(sizes) / 2**20:.2f}")
    print("sampled_node_peak_GiB:", " ".join(f"{k}={v:.2f}" for k,v in sorted(memory.items())))


if __name__ == "__main__":
    for arg in sys.argv[1:]:
        summarize(Path(arg))
