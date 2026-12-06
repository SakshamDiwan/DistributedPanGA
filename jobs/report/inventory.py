"""Extract the final evaluation manifest from a versioned trial catalog and saved artifacts."""
import argparse
import csv
import hashlib
import os
import re
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "spgemm"))
from epoch_metrics import summarize as epoch_metrics
from metrics import fields

EXTRAS = ("slurm_state exit_code allocated_s measured_status revision executable_sha256 "
          "wall_s peak_node_gib peak_rank_gib producer_mib maximum_node_increment_gib epochs replay "
          "seed_count pipeline_node_hours allocated_node_hours paf_sha256 reference_path").split()


def elapsed(value):
    days, text = value.split("-") if "-" in value else ("0", value)
    hours, minutes, seconds = map(int, text.split(":"))
    return int(days) * 86400 + 3600 * hours + 60 * minutes + seconds


def accounts(jobs):
    output = subprocess.check_output(
        ["sacct", "-XnP", "-j", ",".join(sorted(jobs)), "-o", "JobIDRaw,State,ExitCode,Elapsed"], text=True)
    return {j: (state, code, elapsed(t)) for j, state, code, t in
            (line.split("|") for line in output.splitlines())}


def resolve(base, value):
    if value.startswith("$SCRATCH/"):
        return base / value.removeprefix("$SCRATCH/")
    return Path(value)


def digest(binary):
    with binary.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def update(row, base, states):
    job = row["job_id"].split("_")[0]
    job_state, code, allocated = states.get(row["job_id"], states.get(job, ("UNAVAILABLE", "", 0)))
    row.update(slurm_state=job_state, exit_code=code, allocated_s=allocated)
    root = resolve(base, row["result_path"])
    if not root.exists():
        row["measured_status"] = job_state.lower()
        return
    build = next((p / "build.txt" for p in (root, *root.parents[:3]) if (p / "build.txt").is_file()), None)
    if build:
        revisions = re.findall(r"(?m)^[0-9a-f]{40}$", build.read_text())
        if revisions:
            row["revision"] = revisions[-1]
        expected = next((p / "binary.sha256" for p in (root, *root.parents[:3]) if (p / "binary.sha256").is_file()), None)
        if expected:
            row["executable_sha256"] = expected.read_text().split()[0]
        elif revisions and row["role"] in {"measured", "profile"}:
            archive = base / ("pga-spgemm-build-" + revisions[-1]) / "binary.sha256"
            if archive.is_file():
                # Only use the hash when the original immutable build record also matches.
                if (archive.parent / "build.txt").read_bytes() == build.read_bytes():
                    row["executable_sha256"] = archive.read_text().split()[0]
    if (root / "reference.path").is_file():
        row["reference_path"] = (root / "reference.path").read_text().strip()
    gate = row["gate"]
    passed = bool(gate and resolve(base, gate).is_file())
    row["measured_status"] = ("passed" if passed else "candidate" if (root / "CANDIDATE").exists()
                              else "artifact_only" if job_state == "COMPLETED" else job_state.lower())
    if (root / "paf.sha256").is_file():
        row["paf_sha256"] = (root / "paf.sha256").read_text().split()[0]
    if (root / "seconds").is_file() and (root / "seconds").stat().st_size and passed:
        row["wall_s"] = (root / "seconds").read_text().strip()
        row["pipeline_node_hours"] = f"{float(row['wall_s']) * int(row['nodes']) / 3600:.6f}"
        if row["exclusive_allocation"] == "yes":
            row["allocated_node_hours"] = f"{allocated * int(row['nodes']) / 3600:.6f}"
        if (root / "merge.err").is_file():
            try:
                _, _, producer, rss, node, increment, epochs, replay, seeds = epoch_metrics(root)
                row.update(producer_mib=producer, peak_rank_gib=rss, peak_node_gib=node,
                           maximum_node_increment_gib=increment, epochs=epochs, replay=replay, seed_count=seeds)
            except (ValueError, KeyError, IndexError) as e:
                # Older logs can lack stage HWM and epoch fields. Keep the certified wall observation.
                print(f"{root}: {e}", file=sys.stderr)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("catalog", type=Path)
    p.add_argument("manifest", type=Path)
    a = p.parse_args()
    base = Path(os.environ["SCRATCH"])
    with a.catalog.open() as f:
        reader = csv.DictReader(f, delimiter="\t")
        cols = reader.fieldnames
        rows = list(reader)
    states = accounts({r["job_id"].split("_")[0] for r in rows if r["job_id"]})
    for row in rows:
        update(row, base, states)
    with a.manifest.open("w") as f:
        writer = csv.DictWriter(f, fieldnames=[*cols, *EXTRAS], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
