"""Generate vector figures from certified, comparable repetitions in trials.tsv."""
import argparse
import csv
import os
from pathlib import Path
from statistics import mean, median
from collections import defaultdict
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path[:0] = [str(REPO / "jobs/report"), str(REPO / "jobs/spgemm")]
from queue_trace import summarize as queue_profile
from epoch_stages import summarize as stage_profile
from metrics import fields

BLUE, ORANGE, GREY, GREEN = "#2467a6", "#bc4f17", "#637285", "#187860"
plt.rcParams.update({
    "font.size": 8.5, "pdf.fonttype": 42, "axes.spines.top": False,
    "axes.spines.right": False, "axes.grid": True, "axes.axisbelow": True,
    "grid.color": "#e2e6eb", "grid.linewidth": .6, "legend.frameon": False,
    "savefig.bbox": "tight",
})


def results(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write_table(path, rows):
    if not rows:
        return
    with path.open("w") as out:
        writer = csv.DictWriter(out, rows[0].keys(), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def save(fig, output, name):
    fig.savefig(output / f"{name}.pdf", metadata={"CreationDate": None, "ModDate": None})
    fig.savefig(output / f"{name}.png", dpi=180)
    plt.close(fig)


def select(rows, cohorts, **settings):
    return [r for r in rows if r["cohort"] in cohorts and
            all(r[k] == str(v) for k, v in settings.items())]


def validate_group(rows):
    good = [r for r in rows if r["measured_status"] == "passed" and
            r["wall_s"] not in ("", "NA") and r["peak_node_gib"] not in ("", "NA")]
    if len({r["job_id"] for r in good}) != len(good):
        raise ValueError("repeated observations from the same allocation in a performance cohort")
    for key in ("executable_sha256", "revision", "paf_sha256", "nodes", "ranks", "ranks_per_node",
                "algorithm", "storage", "frequency", "budget_bytes", "dataset"):
        values = {r[key] for r in good}
        if len(values) > 1 or (values in ({""}, {"NA"}) and key in {"executable_sha256", "revision", "paf_sha256"}):
            raise ValueError(f"incompatible performance cohort field {key}: {values}")
    return good


def interval(ax, x, group, key, color):
    values = [float(r[key]) for r in group]
    avg = median(values)
    ax.scatter([x] * len(values), values, color=color, alpha=.35, s=16, zorder=3)
    ax.errorbar(x, avg, yerr=[[avg-min(values)], [max(values)-avg]],
                color=color, fmt="o", capsize=3, linewidth=1.1, zorder=4)
    return avg


def scaling(rows, output, coverage):
    for f in (50, 100):
        points = {}
        for nodes in (8, 16, 32, 64):
            raw = select(rows, {"scale", "scale_budget"}, frequency=f, nodes=nodes,
                         ranks=nodes*8, budget_bytes=4<<30)
            good = validate_group(raw)
            coverage.append(dict(figure=f"scaling_f{f}", configuration=f"{nodes} nodes / {nodes*8} ranks",
                                 successful=len(good), required=3, jobs=",".join(r["job_id"] for r in raw) or "NA"))
            if len(good) >= 3:
                points[nodes] = good
        if len(points) < 2:
            continue
        if len({r["executable_sha256"] for group in points.values() for r in group}) != 1:
            raise ValueError("scaling series mixes binaries")
        if len({r["paf_sha256"] for group in points.values() for r in group}) != 1:
            raise ValueError("scaling series lacks exact output equality")
        xs = list(points)
        fig, (ax, mem) = plt.subplots(1, 2, figsize=(7.15, 2.8), layout="constrained")
        ys = [interval(ax, x, points[x], "wall_s", BLUE) for x in xs]
        ms = [interval(mem, x, points[x], "peak_node_gib", GREEN) for x in xs]
        ax.plot(xs, ys, color=BLUE, label="Measured median")
        ax.plot(xs, [ys[0]*xs[0]/x for x in xs], ls="--", color=GREY, label="Ideal from first point")
        mem.plot(xs, ms, color=GREEN)
        for panel in (ax, mem):
            panel.set_xscale("log", base=2)
            panel.set_xticks(xs, [f"{x}\n({x*8})" for x in xs])
            panel.set_xlabel("Nodes (MPI ranks)")
        ax.set_ylabel("Pipeline wall time (s)")
        mem.set_ylabel("Peak whole-node memory (GiB)")
        ax.legend(loc="best")
        fig.suptitle(f"Human chr6 · f={f} · 8 ranks/node · 4 GiB per producer")
        save(fig, output, f"human_strong_scaling_f{f}")


def ablation(rows, output, coverage):
    labels = ["Native RMA", "Native bounded", "SpGEMM RMA", "SpGEMM bounded"]
    groups = []
    for label in labels:
        kind, mode = label.lower().split()
        raw = select(rows, {"ablation"}, algorithm="fastga" if kind=="native" else "spgemm", storage=mode)
        good = validate_group(raw)
        groups.append(good)
        coverage.append(dict(figure="ablation", configuration=label, successful=len(good), required=3,
                             jobs=",".join(r["job_id"] for r in raw) or "NA"))
    if min(map(len, groups)) < 3:
        return
    if len({r["paf_sha256"] for group in groups for r in group}) != 1:
        raise ValueError("ablation references differ")
    fig, axs = plt.subplots(1, 2, figsize=(7.15, 2.8), layout="constrained")
    for panel, key, ylabel in zip(axs, ("wall_s", "peak_node_gib"), ("Pipeline wall time (s)", "Peak whole-node memory (GiB)")):
        for i, group in enumerate(groups):
            interval(panel, i, group, key, ORANGE if i%2 else BLUE)
        panel.set_xticks(range(4), [label.replace(" ", "\n", 1) for label in labels])
        panel.set_ylabel(ylabel)
        panel.set_xlim(-.5, 3.5)
    fig.suptitle("Yeast7 · f=100 · 2 nodes × 4 ranks · bounded 64 MiB")
    save(fig, output, "yeast7_four_way_ablation")


def budgets(rows, output, coverage):
    points = {}
    for n in (1, 4, 8, 16):
        raw = select(rows, {"budget", "scale_budget"}, dataset="human_chr6", frequency=100,
                     nodes=16, ranks=128, budget_bytes=n<<30)
        good = validate_group(raw)
        coverage.append(dict(figure="budget", configuration=f"{n} GiB/rank", successful=len(good),
                             required=3, jobs=",".join(r["job_id"] for r in raw) or "NA"))
        if len(good) >= 3:
            points[n] = good
    if len(points) < 2:
        return
    fig, ax = plt.subplots(figsize=(4.65, 3.0), layout="constrained")
    for n, group in points.items():
        x = [float(r["peak_node_gib"]) for r in group]
        y = [float(r["wall_s"]) for r in group]
        mx, my = median(x), median(y)
        ax.scatter(x, y, color=BLUE, alpha=.35)
        ax.errorbar(mx, my, xerr=[[mx-min(x)], [max(x)-mx]], yerr=[[my-min(y)], [max(y)-my]],
                    marker="o", capsize=4, color=BLUE)
        ax.annotate(f"{n} GiB", (mx, my), xytext=(6, 6), textcoords="offset points")
    ax.set(xlabel="Measured peak whole-node memory (GiB)", ylabel="Pipeline wall time (s)",
           title="Human chr6 · f=100 · 16 nodes × 8 ranks")
    save(fig, output, "human_budget_sensitivity")


def profiles(rows, output, coverage):
    fit_rows, metric_rows, paired, stage_rows, outliers = [], [], [], [], []
    profiles_by_f = {}
    for f in (50, 100):
        on_raw = select(rows, {"profile_on"}, frequency=f)
        off_raw = select(rows, {"profile_off"}, frequency=f)
        on, off = validate_group(on_raw), validate_group(off_raw)
        for mode, good, raw in (("on", on, on_raw), ("off", off, off_raw)):
            coverage.append(dict(figure="cost_rma", configuration=f"f{f} profile {mode}", successful=len(good),
                                 required=3, jobs=",".join(r["job_id"] for r in raw) or "NA"))
        # A performance figure requires three pairs that share the same PAF.
        pairs = set(r["job_id"] for r in on) & set(r["job_id"] for r in off)
        if len(pairs) < 3:
            continue
        if len({r["paf_sha256"] for r in on + off}) != 1:
            raise ValueError("profiling changes the PAF")
        times = {r["job_id"]: float(r["wall_s"]) for r in off}
        for r in on:
            if r["job_id"] in pairs:
                paired.append(dict(frequency=f, job_id=r["job_id"], off_s=times[r["job_id"]],
                                   on_s=float(r["wall_s"]),
                                   delta_percent=100*(float(r["wall_s"])/times[r["job_id"]]-1)))
        trial = sorted((r for r in on if r["job_id"] in pairs), key=lambda r: float(r["wall_s"]))[len(pairs)//2]
        root = Path(trial["result_path"].replace("$SCRATCH", os.environ["SCRATCH"], 1))
        data, fit, mpi = queue_profile(root)
        for item in sorted(data, key=lambda r: abs(r["observed_s"] - r["predicted_s"]), reverse=True)[:5]:
            outliers.append(dict(frequency=f, job_id=trial["job_id"], **item))
        fit_rows.append(dict(frequency=f, job_id=trial["job_id"], **fit))
        metric_rows.append(dict(frequency=f, job_id=trial["job_id"], **mpi))
        stages = stage_profile(root)
        with (root / "pga-mpi-merge.timing.csv").open() as src:
            timing, = csv.DictReader(src)
        driver = {f"driver_{key}": timing[key] for key in
                  ("extract_s", "sort_s", "merge_s", "alignments_s")}
        stage_rows.append(dict(frequency=f, job_id=trial["job_id"], wall_s=trial["wall_s"], **driver, **stages))
        profiles_by_f[f] = (data, fit)
        write_table(output / f"held_out_queue_items_f{f}.tsv", data)
    write_table(output / "cost_metrics.tsv", fit_rows)
    write_table(output / "rma_metrics.tsv", metric_rows)
    write_table(output / "profiling_overhead.tsv", paired)
    write_table(output / "profile_stage_metrics.tsv", stage_rows)
    write_table(output / "cost_outliers.tsv", outliers)
    if not profiles_by_f:
        return
    fig, axs = plt.subplots(1, len(profiles_by_f), figsize=(7.15, 3.2), squeeze=False, layout="constrained")
    for ax, (f, (data, fit)) in zip(axs[0], profiles_by_f.items()):
        for kind, color, label in (("batch", BLUE, "Batch"), ("giant-window", ORANGE, "Giant window")):
            scatter = [(r["predicted_s"], r["observed_s"]) for r in data
                       if r["kind"] == kind and r["predicted_s"] > 0 and r["observed_s"] > 0]
            if scatter:
                xs, ys = zip(*scatter)
                ax.scatter(xs, ys, s=8, color=color, alpha=.45, linewidths=0, label=label)
        positive = [r[k] for r in data for k in ("predicted_s", "observed_s") if r[k] > 0]
        ax.plot((min(positive), max(positive)), (min(positive), max(positive)), color=GREY, ls="--", lw=1)
        ax.set(xscale="log", yscale="log", xlabel="Predicted item service (s)", ylabel="Measured item service (s)",
               title=f"f={f} · Spearman {fit['spearman']:.2f}")
        ax.legend(loc="lower right")
    fig.suptitle("Yeast7 · held-out scheduler items · 2 nodes × 4 ranks")
    save(fig, output, "predicted_vs_actual_queue_cost")
    fig, (rma_ax, sync_ax) = plt.subplots(1, 2, figsize=(7.15, 3.0), layout="constrained")
    for i, row in enumerate(metric_rows):
        x = i * 4
        for k, phase in enumerate(("claim", "metadata", "payload")):
            issue, flush = (row[f"{phase}_{kind}_s"] for kind in ("issue", "flush"))
            rma_ax.bar(x+k, issue, color=BLUE, label="Issue" if i+k == 0 else None)
            rma_ax.bar(x+k, flush, bottom=issue, color=ORANGE, label="Completion" if i+k == 0 else None)
    rma_ax.set_xticks([4*i+j for i in range(len(metric_rows)) for j in range(3)],
                      [label for r in metric_rows for label in (f"Claim\nf{r['frequency']}", "Index", "Seeds")], fontsize=7)
    rma_ax.set_ylim(0, 1.3 * max(row[f"{phase}_issue_s"] + row[f"{phase}_flush_s"]
                               for row in metric_rows for phase in ("claim", "metadata", "payload")))
    rma_ax.set_ylabel("Mean rank time (s)")
    rma_ax.set_title("One-sided requests")
    rma_ax.legend(loc="upper left", fontsize=7)
    columns = [("queue_publish_s", "Publication"), ("cleanup_size_exchange_s", "Size exchange"),
               ("cleanup_payload_exchange_s", "Payload exchange"), ("window_release_s", "Window release")]
    for i, row in enumerate(metric_rows):
        for j, (key, label) in enumerate(columns):
            sync_ax.barh(j + (i - .5)*.3, row[key], height=.28, color=[GREEN,GREY][i],
                         label=f"f={row['frequency']}" if j == 0 else None)
    sync_ax.set_yticks(range(len(columns)), [label for _,label in columns])
    sync_ax.set_xlabel("Mean rank time (s)")
    sync_ax.set_title("Coordination and collectives")
    sync_ax.legend(loc="best")
    fig.suptitle("Yeast7 · 64 MiB producer epochs · 2 nodes × 4 ranks")
    save(fig, output, "mpi_rma_and_synchronization")


def trial_stages(rows, output):
    collected = []
    for row in rows:
        if row["measured_status"] != "passed" or row["wall_s"] in ("", "NA"):
            continue
        root = Path(row["result_path"].replace("$SCRATCH", os.environ["SCRATCH"], 1))
        pipeline = root / "pga-mpi-merge.timing.csv"
        if not pipeline.is_file():
            continue
        with pipeline.open() as src:
            record, = csv.DictReader(src)
        measurements = {f"driver_{key}": record[key] for key in
                        ("extract_s", "sort_s", "merge_s", "alignments_s")}
        try:
            stages = stage_profile(root)
        except (ValueError, KeyError, IndexError):
            continue
        collected.append({key: row[key] for key in ("job_id", "result_path", "revision", "dataset",
                                                  "frequency", "cohort", "wall_s")} |
                         measurements | stages)
    write_table(output / "trial_stage_metrics.tsv", collected)


def human_queue(rows, output):
    records = []
    for trial in rows:
        if (trial["dataset"] != "human_chr6" or trial["storage"] not in {"rma", "bounded"}
                or trial["measured_status"] != "passed" or trial["wall_s"] == "NA"):
            continue
        root = Path(trial["result_path"].replace("$SCRATCH", os.environ["SCRATCH"], 1))
        lines = (root / "merge.err").read_text().splitlines()
        totals = defaultdict(list)
        for line in lines:
            if line.startswith("[align] rank "):
                rank = int(line.split()[2].rstrip(":"))
                totals[rank].append(fields([line], "[align] rank ")[0])
        ranks = int(trial["ranks"])
        epochs = int(trial["epochs"])
        if len(totals) != ranks or any(len(rows) != epochs for rows in totals.values()):
            raise ValueError(f"incomplete queue accounting in {root}")
        workers = [row for each in totals.values() for row in each]
        items = sum(int(row["items"]) for row in workers)
        skew = 0.0
        for epoch in zip(*totals.values()):
            work = [sum(float(r[k]) for k in ("claim_s", "locate_s", "fetch_s", "align_s"))
                    for r in epoch]
            skew += max(work) - mean(work)
        phases = {f"mean_rank_{key}": round(sum(float(r[key]) for r in workers) / ranks, 4)
                  for key in ("claim_s", "locate_s", "fetch_s", "align_s", "clean_s", "wait_s")}
        records.append(dict(job_id=trial["job_id"], nodes=trial["nodes"], ranks=ranks,
                            frequency=trial["frequency"], epochs=epochs,
                            queue_claims=items+ranks*epochs, metadata_gets=items*ranks,
                            metadata_bytes=16*items*ranks,
                            logical_seed_payload_bytes=sum(int(w["fetched_bytes"]) for w in workers),
                            mean_arrival_skew_proxy_s=round(skew, 4), **phases))
    write_table(output / "human_queue_metrics.tsv", records)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--manifest", type=Path, default=HERE/"trials.tsv")
    p.add_argument("--output", type=Path, default=HERE/"fig")
    a = p.parse_args()
    a.output.mkdir(parents=True, exist_ok=True)
    rows = results(a.manifest)
    coverage = []
    for figure in (scaling, ablation, budgets, profiles):
        figure(rows, a.output, coverage)
    write_table(a.output / "coverage.tsv", coverage)
    trial_stages(rows, a.output)
    human_queue(rows, a.output)


if __name__ == "__main__":
    main()
