"""Summarize actual queue items and RMA traces from an opt-in evaluation run."""
import csv
from collections import defaultdict
from pathlib import Path
from statistics import mean, median
import sys

REPO = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(REPO / "scripts"), str(REPO / "jobs/spgemm")]
from analyze_align_balance import pearson, spearman
from metrics import fields


def rows(path):
    with path.open() as src:
        return list(csv.DictReader(src, delimiter="\t"))


def summarize(directory):
    host = {int(p[0]): p[1] for p in
            (line.split() for line in (directory.parent.parent / "placement").read_text().splitlines())}
    logs = (directory / "merge.err").read_text().splitlines()
    workers = fields(logs, "[align] rank ")
    expected_items = sum(int(row["queue_items"]) for row in fields(logs, "[align] giants="))
    expected_payload = sum(int(row["fetched_bytes"]) for row in workers)
    calls = fields(logs, "[queue-rma]")
    cleanup = fields(logs, "[cleanup-profile]")
    items = []
    total_by_target = defaultdict(int)
    same_node = 0
    for rank, machine in host.items():
        for row in rows(directory / f"queue-perf.rank{rank}.tsv"):
            items.append(row | {"rank": rank})
        for row in rows(directory / f"queue-targets.rank{rank}.tsv"):
            target = int(row["target_rank"])
            value = int(row["payload_bytes"])
            total_by_target[rank] += value
            if host[target] == machine:
                same_node += value
    keys = {(row["epoch_first"], row["item"]) for row in items}
    if len(items) != expected_items or len(keys) != len(items):
        raise ValueError("missing or duplicate queue item timing")
    payload = sum(int(row["payload_bytes"]) for row in items)
    if payload != expected_payload or payload != sum(total_by_target.values()):
        raise ValueError("logical payload accounting disagrees")
    if len(calls) != len(workers) or len(cleanup) != len(workers):
        raise ValueError("missing rank/epoch communication records")
    if not all(int(row["mpi_payload"]) for row in calls):
        raise ValueError("file reads are outside this RMA summary")

    nranks = len(host)
    mpi = {k: sum(float(row[k]) for row in calls)/nranks for k in (
        "claim_issue_s", "claim_flush_s", "metadata_issue_s", "metadata_flush_s",
        "payload_issue_s", "payload_flush_s")}
    mpi.update(align_s=sum(float(r["align_s"]) for r in workers) / nranks,
               queue_publish_s=sum(float(r["share_s"]) for r in workers) / nranks,
               window_release_s=sum(float(r["wait_s"]) for r in workers) / nranks,
               cleanup_size_exchange_s=sum(float(r["size_exchange_s"]) for r in cleanup) / nranks,
               cleanup_payload_exchange_s=sum(float(r["payload_exchange_s"]) for r in cleanup) / nranks,
               cleanup_local_cpu_s=sum(float(r["pack_cpu_s"]) + float(r["local_cpu_s"]) for r in cleanup) / nranks)
    for k in ("claims", "metadata_gets", "payload_gets"):
        mpi[k] = sum(int(row[k]) for row in calls)
    mpi.update(metadata_bytes=16*mpi["metadata_gets"], payload_bytes=payload,
               same_node_payload_bytes=same_node, remote_payload_bytes=payload-same_node, items=len(items))
    if mpi["metadata_gets"] != len(items) * nranks or mpi["claims"] != len(items) + len(workers):
        raise ValueError("one-sided request counts disagree with the queue")

    # A held-out fifth of identities tests the throughput calibration. The
    # predictor is the original capped-band cost, independent of the timer.
    for row in items:
        row["cost"] = float(row["est_band_cost"])
        row["observed_s"] = float(row["service_s"])
    train = [r for r in items if int(r["item"]) % 5 != 0]
    test = [r for r in items if int(r["item"]) % 5 == 0]
    rate = median(r["observed_s"] / r["cost"] for r in train if r["cost"] > 0)
    for r in items:
        r["predicted_s"] = rate * r["cost"]
    predicted = [r["predicted_s"] for r in test]
    observed = [r["observed_s"] for r in test]
    errors = [abs(a - b) for a, b in zip(predicted, observed)]
    top = max(len(test) // 10, 1)
    costly = set(sorted(range(len(test)), key=lambda i: -predicted[i])[:top])
    slow = set(sorted(range(len(test)), key=lambda i: -observed[i])[:top])
    fit = dict(items=len(items), holdout_items=len(test), rate=rate,
               pearson=pearson(predicted, observed), spearman=spearman(predicted, observed),
               mae_s=mean(errors), weighted_absolute_error= sum(errors)/sum(observed),
               top_decile_overlap=len(costly & slow)/top)
    return test, fit, mpi
