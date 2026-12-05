"""Summarize terminal production runs and distinguish alignment, PAF and comparison gates."""
import argparse
import json
import os
import re
import subprocess
from pathlib import Path


def summarize(root, job):
    d = root / f"pga-spgemm-{job}"
    accounting = subprocess.check_output(
        ["sacct", "-XnP", "-j", job, "-o", "JobIDRaw,State,ExitCode,Elapsed"], text=True
    ).strip()
    result = dict(job=job, accounting=accounting, passed=(d/"PASS").exists(),
                  counts_match=(d/"counts-match").is_file(), paf_match=(d/"paf-match").exists())
    if not (d/"merge.err").is_file():
        return result
    peaks, sums, ranks = {}, {}, set()
    def maximum(k, value):
        peaks[k] = max(value, peaks.get(k, 0))
    for line in (d/"merge.err").open(errors="replace"):
        fields = dict(re.findall(r"(\w+)=([^\s,]+)",line))
        if line.startswith("[align] rank ") and "align_s" in fields:
            ranks.add(line.split()[2].rstrip(":"))
            for k, v in fields.items():
                if k.endswith("_s") or k=="max_item_bytes":
                    maximum(k, float(v))
                if k in ("items","local_seeds","fetched_bytes"):
                    sums[k] = sums.get(k,0)+int(v)
        elif line.startswith(("[seed-count]", "[seed-fill]", "[seed-store]")):
            for k in ("build_s","count_s","fill_s","publish_s","factor_bytes","producer_bytes"):
                if k in fields:
                    maximum("seed_"+k,float(fields[k]))
        elif line.startswith("[mem-node]"):
            maximum("node_gib",float(fields["peak_gb"])*1e6/(1<<20))
        elif line.startswith("[pr1-mem]"):
            maximum("rank_gib",int(fields["overall_peak_kb"])/(1<<20))
    result.update(alignment_summaries=len(ranks), maxima=peaks, totals=sums)
    for name in ("seconds","paf.lines","paf.sha256","counts-match"):
        if (d/name).is_file():
            result[name]=(d/name).read_text().strip()
    if (d/"gate.json").is_file():
        proj=json.loads((d/"gate.json").read_text())["max_node_gib"]
        result["projected_peak_gib"]=max(proj[key] for key in ("fill","plan","align"))
        if result["passed"] and "node_gib" in peaks:
            result["actual_minus_projected_gib"]=peaks["node_gib"]-result["projected_peak_gib"]
    return result


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("jobs",nargs="+",type=int)
    args=parser.parse_args()
    for j in args.jobs:
        print(json.dumps(summarize(Path(os.environ["SCRATCH"]),str(j)),sort_keys=True))
