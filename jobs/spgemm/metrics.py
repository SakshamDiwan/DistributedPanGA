"""Print TSV for passed benchmark pairs. Usage: python3 metrics.py JOB_DIR ..."""
import csv
from pathlib import Path
import re
import sys


def fields(lines, prefix):
    return [dict(re.findall(r'(\w+)=([^ ]+)', line.strip())) for line in lines
            if line.startswith(prefix)]


def summary(path):
    lines = (path / "merge.err").read_text().splitlines()
    count = fields(lines, "[seed-count]")
    fill = fields(lines, "[seed-fill]")
    rss = fields(lines, "[pr1-mem]")
    nodes = [r for r in fields(lines, "[mem-node]") if r["stage"] == "run_peak"]
    directory = path.parent
    dataset, freq, ranks = directory.name.rsplit("-", 2)
    n = int(ranks[1:])
    assert len(count) == len(fill) == len(rss) == n
    def maximum(rows, key):
        return max(float(row[key]) for row in rows)
    fill_time = {r["rank"]: float(r["fill_s"]) for r in fill}
    kernel = max(float(r["build_s"]) + float(r["count_s"]) + fill_time[r["rank"]]
                 for r in count)
    return [directory.parent.name.rsplit("-", 1)[1], dataset, freq[1:], len(nodes), n,
            path.name, maximum(count, "build_s"), maximum(count, "count_s"),
            maximum(fill, "fill_s"), kernel, maximum(count, "factor_bytes") / 2**20,
            maximum(rss, "overall_peak_kb") / 2**20, maximum(nodes, "peak_gb") * 1e6 / 2**20,
            float((path / "seconds").read_text()), sum(int(r["seeds"]) for r in fill),
            int(fill[0]["tasks"]), (path / "paf.sha256").read_text().split()[0]]


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow("job dataset f nodes ranks kernel build_s count_s fill_s kernel_s factor_MiB rank_GiB node_GiB wall_s seeds tasks paf_sha256".split())
    for arg in sys.argv[1:]:
        for passed in sorted(Path(arg).glob("*/PASS")):
            for kernel in ("fastga", "spgemm"):
                writer.writerow([f"{v:.6f}" if isinstance(v, float) else v
                                 for v in summary(passed.parent / kernel)])
