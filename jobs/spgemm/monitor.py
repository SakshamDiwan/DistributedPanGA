"""Wait for numeric allocation IDs, then write a TSV suitable for experiment records."""
import argparse
import csv
import os
from pathlib import Path
import subprocess
import time

TERMINAL = set("BOOT_FAIL CANCELLED COMPLETED DEADLINE FAILED NODE_FAIL OUT_OF_MEMORY PREEMPTED REVOKED SPECIAL_EXIT TIMEOUT".split())


def query(*args):
    return subprocess.check_output(args, text=True, timeout=30).splitlines()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("jobs", nargs="+", type=int)
    p.add_argument("--interval", type=int, default=90, help="seconds between checks")
    p.add_argument("--timeout", type=int, default=86400, help="overall wait in seconds")
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--log-dir", type=Path, default=Path.home() / "pga-jobs/spgemm")
    args = p.parse_args()
    if min(args.interval, args.timeout, *args.jobs) <= 0:
        p.error("job IDs and wait times must be positive")
    pending = set(map(str, args.jobs))
    records = {}
    deadline = time.monotonic() + args.timeout
    while pending:
        try:
            active = set(query("squeue", "--me", "-h", "-o", "%i"))
            absent = pending - active
            if absent:
                rows = query("sacct", "-XnP", "-j", ",".join(sorted(absent)),
                             "-o", "JobIDRaw,JobName%100,State%40,ExitCode,Elapsed")
                for line in rows:
                    job, name, state, code, elapsed = line.split("|")
                    if job in absent and state.split()[0] in TERMINAL:
                        records[job] = (state, code, elapsed, args.log_dir / f"{name}.{job}.log")
                        pending.discard(job)
        except (subprocess.SubprocessError, OSError) as e:
            print(f"Slurm query unavailable: {e}", flush=True)
        remaining = deadline - time.monotonic()
        if not pending or remaining <= 0:
            break
        time.sleep(min(remaining, args.interval))
    with args.output.open("w") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(("job", "state", "exit_code", "elapsed", "batch_log", "scratch"))
        for job in dict.fromkeys(map(str, args.jobs)):
            rec = records.get(job, ("MONITOR_TIMEOUT", "", "", ""))
            writer.writerow((job, *rec, f"{os.environ['SCRATCH']}/pga-spgemm-{job}"))
    if pending:
        return 2
    return int(any(r[:2] != ("COMPLETED", "0:0") for r in records.values()))


if __name__ == "__main__":
    raise SystemExit(main())
