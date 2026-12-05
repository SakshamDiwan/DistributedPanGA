"""Summarize measured node interval peaks and predicted concurrent epoch payloads."""
import json
import sys
from collections import defaultdict
from pathlib import Path
from statistics import median
from metrics import fields


def summarize(path):
    if not (path/"PASS").is_file(): raise ValueError("preflight did not pass")
    lines=(path/"merge.err").read_text().splitlines()
    config,=fields(lines,"[bounded]")
    ranks={int(r):h for r,h in (line.split() for line in (path/"ranks").read_text().splitlines())}
    sizes=defaultdict(int)
    maxima=[]
    for r,host in ranks.items():
        rows=[tuple(map(int,line.split())) for line in (path/f"epoch-bytes.rank{r}.tsv").read_text().splitlines()[1:]]
        maxima.append(max(row[3] for row in rows)/(1<<20))
        for epoch,_,_,local in rows: sizes[host,epoch]+=local
    phases=defaultdict(float); marker=defaultdict(dict)
    for m in fields(lines,"[mem-node]"):
        phases[m["stage"]]=max(phases[m["stage"]],float(m["peak_gb"])/1.048576)
        marker[m["host"]][m["stage"]]=m
    histogram_increase=max((float(row["epoch_histogram"]["peak_gb"])-float(row["epoch_index"]["used_gb"]))/1.048576 for row in marker.values())
    return dict(epochs=int(config["epochs"]),max_fill_visits=int(config["max_anchor_visits"]),
                planned_rank_peak_mib=[round(v,3) for v in (min(maxima),median(maxima),max(maxima))],
                max_node_epoch_gib=round(max(sizes.values())/(1<<30),3),
                sampled_node_gib={k:round(v,3) for k,v in phases.items()},
                histogram_above_index_gib=round(histogram_increase,3))


if __name__=="__main__":
    print(json.dumps(summarize(Path(sys.argv[1])),indent=2))
