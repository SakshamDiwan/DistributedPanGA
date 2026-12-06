"""Conservative epoch live-set projection from the validated human census log."""
import argparse
import re
from pathlib import Path

GIB = 1 << 30


def fields(log, tag):
    return [dict(re.findall(r"(\w+)=([^\s,]+)", line)) for line in log.splitlines()
            if line.startswith("[" + tag + "]")]


def project(path, budget, emit=True, node_counts=(16, 32)):
    log = path.read_text()
    result, = fields(log,"feasibility")
    producers = fields(log,"producer")
    band = fields(log,"band-memory")
    entries = {int(rank):int(n) for rank,n in re.findall(r"\[merge\] rank (\d+): adapter (\d+) entries",log)}
    if len(entries) != int(result["ranks"]) or len(producers) != len(entries) or len(band) != len(entries):
        raise ValueError("incomplete rank coverage")
    rss = max(int(p["count_rss_kib"])*1024 for p in producers)
    rows = 16*max(entries.values())
    os_mem = (max(float(p["peak_gb"]) for p in fields(log,"mem-node") if p["stage"]=="start")+.05)*1e6*1024
    genome = int(result["shared_genome_bytes"])
    worker = 3*(1+int(result["max_item_bytes"]))+int(result["max_sort_bytes"])
    local = max(int(p["local_records_bound"]) for p in band)
    owner = max(int(p["owner_records_bound"]) for p in band)
    capacity = max(1<<20,1 << (local-1).bit_length())
    largest = max(int(p["local_max_task"]) for p in producers)
    temp = 8*largest + 4*min(1+(int(result["max_diagonal"])>>6),8*largest+64)
    hist = max(36*capacity+temp,24*(capacity+local),24*(local+owner)+2*GIB,
               48*owner,24*owner+largest*int(result["seed_width"]))
    # An epoch's owner mapping differs only by a cyclic shift of task index.
    # Any epoch therefore receives at most the largest all-task owner volume.
    placement = {}
    for nodes in node_counts:
        rpn, rem=divmod(len(entries),nodes)
        if rem:
            raise ValueError("unequal block placement")
        live = os_mem+genome+16*GIB+rpn*(rss+rows+budget+worker+hist+2*GIB)
        placement[nodes] = live/GIB
        if emit:
            print(f"nodes={nodes} epoch_gib={budget/GIB:.3f} worker_gib={worker/GIB:.3f} "
              f"index_gib<={rows/GIB:.3f} histogram_gib<={hist/GIB:.3f} estimated_node_gib={live/GIB:.2f}")

    return placement


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("census",type=Path)
    p.add_argument("--producer-bytes",type=int,default=1<<30)
    args=p.parse_args()
    if args.producer_bytes<=0:
        p.error("positive producer budget required")
    project(args.census,args.producer_bytes)
