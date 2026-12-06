"""Check admission or verify finished full-run epochs against both independent planning logs."""
import argparse
import json
from collections import defaultdict
from pathlib import Path

from metrics import fields
from project_epochs import project


def check(plan, census, run, ceiling_mib, producer_budget):
    if not (plan/"PASS").is_file():
        raise ValueError("preflight did not pass")
    hosts = {line.split()[1] for line in (plan/"ranks").read_text().splitlines()}
    if len(hosts) != 16:
        raise ValueError("preflight did not run on 16 nodes")
    plines = (plan/"merge.err").read_text().splitlines()
    clines = census.read_text().splitlines()
    expected, = fields(clines,"[feasibility]")
    config, = fields(plines,"[bounded]")
    peak = max(float(p["peak_gb"])/1.048576 for p in fields(plines,"[mem-node]") if p["stage"]=="run_peak")
    budget = int(config["producer_limit"])
    if int(config["max_anchor_visits"])>8 or budget != producer_budget:
        raise ValueError("unexpected producer or replay budget")
    n=int(config["epochs"])
    model = project(census, budget, emit=False)[16]
    if max(model,peak)*1024 + 32*1024 > ceiling_mib:
        raise ValueError(f"node headroom insufficient: model {model}, planning {peak}, ceiling MiB {ceiling_mib}")
    if run is None:
        print(json.dumps(dict(epochs=n,plan_peak_gib=peak,model_gib=model,worker_bytes=int(expected["max_item_bytes"]))))
        return
    lines = (run/"merge.err").read_text().splitlines()
    actual_config, = fields(lines,"[bounded]")
    for key in ("epochs","tasks","producer_limit","max_anchor_visits"):
        if config[key] != actual_config[key]:
            raise ValueError(f"plan changed: {key}")
    pieces = defaultdict(list)
    for row in fields(lines,"[seed-fill]"):
        pieces[int(row["rank"])].append(int(row["seeds"])*int(expected["seed_width"]))
    for rank in range(int(expected["ranks"])):
        ref = [int(s.split()[-1]) for s in (plan/f"epoch-bytes.rank{rank}.tsv").read_text().splitlines()[1:]]
        if pieces[rank] != ref or len(ref)!=n:
            raise ValueError(f"rank {rank} producer sizes or epoch order differ")
    plans=fields(lines,"[align] giants=")
    if len(plans)!=n: raise ValueError("missing epoch queue")
    for k,other in (("giants","giants"),("blocks","blocks"),("queue_items","items")):
        if sum(int(row[k]) for row in plans)!=int(expected[other]): raise ValueError(k)
    workers=fields(lines,"[align] rank ")
    if len(workers)!=int(expected["ranks"])*n: raise ValueError("missing workers")
    for k,other in (("local_seeds","seeds"),("fetched_bytes","fetch_bytes"),("items","items")):
        if sum(int(row[k]) for row in workers)!=int(expected[other]): raise ValueError(k)
    if max(int(row["max_item_bytes"]) for row in workers)!=int(expected["max_item_bytes"]):
        raise ValueError("largest halo-expanded item differs")
    print("PASS",expected)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("plan",type=Path)
    p.add_argument("census",type=Path)
    p.add_argument("--run",type=Path)
    p.add_argument("--ceiling-mib",type=int,required=True)
    p.add_argument("--producer-budget", type=int, default=1 << 30)
    args=p.parse_args()
    check(args.plan,args.census,args.run,args.ceiling_mib,args.producer_budget)
