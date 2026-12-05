"""Compare summed epoch metrics with a complete run at identical rank count."""
import re
import sys
from collections import Counter
from pathlib import Path


def metrics(path):
    ranks, stores = Counter(), []
    tasks = giants = blocks = items = fetched = largest = 0
    for line in path.open():
        fields = dict(re.findall(r"(\w+)=([\w.-]+)", line))
        if line.startswith("[seed-fill]"):
            ranks[int(fields["rank"])] += int(fields["seeds"])
            if fields["rank"] == "0":
                tasks += int(fields["tasks"])
        elif line.startswith("[align] giants="):
            giants += int(fields["giants"])
            blocks += int(fields["blocks"])
            items += int(fields["queue_items"])
        elif line.startswith("[align] rank ") and "max_item_bytes" in fields:
            fetched += int(fields["fetched_bytes"])
            largest = max(largest, int(fields["max_item_bytes"]))
        elif line.startswith("[seed-store]"):
            stores.append(int(fields["producer_bytes"]))
    if not ranks or not stores:
        # PR #22 logs predate seed-store instrumentation.
        if not ranks or not items:
            raise ValueError(f"incomplete run {path}")
    return (ranks, tasks, giants, blocks, items, fetched, largest), max(stores, default=0)


new, old, limit = sys.argv[1:]
current, peak = metrics(Path(new))
baseline, _ = metrics(Path(old))
if current != baseline or peak > int(limit) or not peak:
    raise ValueError(f"bounded/full difference: {current} vs {baseline}, peak {peak}")
print(f"PASS ranks={len(current[0])} seeds={sum(current[0].values())} tasks={current[1]} "
      f"items={current[4]} fetch={current[5]} max_item={current[6]} producer_peak={peak}")
