"""Print one tab-separated row per completed run (directory of merge.err)."""
import sys
from collections import defaultdict
from pathlib import Path
from metrics import fields


def summarize(path):
    lines=(path/"merge.err").read_text().splitlines()
    rss=fields(lines,"[pr1-mem]")
    nodes=fields(lines,"[mem-node]")
    starts={p["host"]:float(p["peak_gb"]) for p in nodes if p["stage"]=="start"}
    peaks={p["host"]:float(p["peak_gb"]) for p in nodes if p["stage"]=="run_peak"}
    rank_counts=defaultdict(int)
    for p in fields(lines,"[seed-fill]"):
        rank_counts[int(p["rank"])]+=int(p["seeds"])
    # Recover the producer wire width in pre-storage-instrumentation controls.
    width=int(fields(lines,"[pr1]")[0]["seed_bytes"])
    stores=fields(lines,"[seed-store]")
    producer=max((int(p["producer_bytes"]) for p in stores),default=max(rank_counts.values())*width)
    epoch=fields(lines,"[bounded]")
    if len(rss)!=len(rank_counts) or starts.keys()!=peaks.keys():
        raise ValueError(f"incomplete metrics in {path}")
    return (path.name, (path/"seconds").read_text().strip(), f"{producer/2**20:.2f}",
            f"{max(int(p['overall_peak_kb']) for p in rss)/2**20:.3f}",
            f"{max(peaks.values())/1.048576:.2f}",
            f"{max(v-starts[h] for h,v in peaks.items())/1.048576:.2f}",
            epoch[0]["epochs"] if epoch else "1", epoch[0]["max_anchor_visits"] if epoch else "-",
            str(sum(rank_counts.values())))


if __name__=="__main__":
    print("run\twall_s\tproducer_MiB\trank_GiB\tnode_GiB\tnode_increment_GiB\tepochs\treplays\tseeds")
    for arg in sys.argv[1:]:
        print("\t".join(summarize(Path(arg))))
