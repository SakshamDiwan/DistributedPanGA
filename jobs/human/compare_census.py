"""Compare a count-only log to a completed full run at the identical rank count."""
import re
import sys
from pathlib import Path


def entries(path, tag):
    for line in path.open():
        if line.startswith("[" + tag + "]"):
            yield dict(re.findall(r"(\w+)=([^\s,]+)", line))


def compare(new, old):
    result, = entries(new, "feasibility")
    producers = {int(row["rank"]): int(row["seeds"]) for row in entries(new, "producer")}
    fills = list(entries(old, "seed-fill"))
    expected = {int(row["rank"]): int(row["seeds"]) for row in fills}
    align = list(entries(old, "align"))
    queue, = [row for row in align if "queue_items" in row]
    workers = [row for row in align if "fetched_bytes" in row]
    reference = dict(ranks=len(expected), seeds=sum(expected.values()),
                     tasks=int(fills[0]["tasks"]), blocks=int(queue["blocks"]),
                     giants=int(queue["giants"]), items=int(queue["queue_items"]),
                     max_item_bytes=max(int(x["max_item_bytes"]) for x in workers),
                     fetch_bytes=sum(int(x["fetched_bytes"]) for x in workers))
    if producers != expected or len(workers) != len(expected):
        raise ValueError("per-rank counts or worker coverage disagree")
    for key, value in reference.items():
        if int(result[key]) != value:
            raise ValueError(f"{key}: census {result[key]} != full run {value}")
    print("PASS", reference)


if __name__ == "__main__":
    compare(*map(Path, sys.argv[1:]))
