"""Seconds on the slowest rank after accumulating its epochs. Fields overlap."""
import re
import sys
from collections import defaultdict
from pathlib import Path
from metrics import fields

COLUMNS = ("factor_s", "count_s", "fill_s", "cost_s", "split_s", "queue_s",
           "fetch_s", "sort_s", "align_s", "clean_s", "final_sort_s", "convert_s")


def summarize(path):
    lines=(path/"merge.err").read_text().splitlines()
    totals=defaultdict(lambda: defaultdict(float))
    for line in lines:
        if not line.startswith("[align] rank "):
            continue
        r=int(line.split()[2].rstrip(":"))
        v=dict(re.findall(r"(\w+)=([^\s,]+)", line))
        for key in ("fill_s","cost_s","split_s","fetch_s","align_s","clean_s"):
            totals[r][key]+=float(v[key])
        totals[r]["queue_s"]+=sum(float(v[k]) for k in ("claim_s","locate_s","share_s","wait_s"))
    for row in fields(lines,"[seed-count]"):
        r=int(row["rank"]); totals[r]["count_s"]=float(row["count_s"]); totals[r]["factor_s"]=float(row["build_s"])
    for line in lines:
        if line.startswith("[pr1] rank "):
            r=int(line.split()[2].rstrip(":"))
            v=dict(re.findall(r"(\w+)=([^\s,]+)",line))
            totals[r]["sort_s"]=float(v["sort_n_s"])+float(v["sort_c_s"])
            totals[r]["final_sort_s"]=float(v["la_sort_s"])+float(v["la_merge_s"])
            totals[r]["convert_s"]=float(v["convert_s"])
    if not totals: raise ValueError(f"missing ranks: {path}")
    epochs=fields(lines,"[bounded]")
    return {"global_plan_s": float(epochs[0]["planning_s"]) if epochs else 0.0} | {
        key: round(max(rank[key] for rank in totals.values()), 3) for key in COLUMNS
    }


if __name__=="__main__":
    print("run\tglobal_plan\tfactors\tcount\tfill\tcost\tsplit\tqueue_wait\tfetch\tseed_sort\talign\tclean\tfinal_sort\tconvert")
    for arg in sys.argv[1:]:
        print(arg, *(f"{v:.3f}" for v in summarize(Path(arg)).values()), sep="\t")
