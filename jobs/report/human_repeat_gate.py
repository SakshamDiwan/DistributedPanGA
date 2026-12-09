"""Require a same-configuration pilot with measured headroom before repeating."""
import hashlib
import json
import sys
from pathlib import Path

from human_gate import declared_config, fields, log

pilot = Path(sys.argv[1])
reference = Path(sys.argv[2])
ceiling_mib = int(sys.argv[3])
current = Path.cwd()
if not ((pilot / "PASS").is_file() or (pilot / "CANDIDATE").is_file()):
    raise SystemExit("pilot did not complete")
if (pilot / "build.txt").read_bytes() != (current / "build.txt").read_bytes():
    raise SystemExit("pilot used a different binary")
conf, old = declared_config(current), declared_config(pilot)
for key in ("PGA_FREQ", "PGA_SEED_EPOCH_BYTES", "SLURM_NTASKS", "SLURM_CPUS_PER_TASK"):
    if conf[key] != old[key]:
        raise SystemExit(f"pilot configuration differs: {key}")
with reference.open("rb") as f:
    digest = hashlib.file_digest(f, "sha256").hexdigest()
if digest != (pilot / "paf.sha256").read_text().split()[0]:
    raise SystemExit("pilot PAF mismatches the accepted comparison")
peaks = [float(row["peak_gb"]) / 1.048576 for row in fields(log(pilot), "[mem-node]")
         if row["stage"] == "run_peak"]
if len(peaks) != int(conf["SLURM_NTASKS"]) // 8:
    raise SystemExit("pilot peak coverage differs")
peak = max(peaks)
if peak * 1024 + 32 * 1024 > ceiling_mib:
    raise SystemExit("pilot peak lacks 32 GiB headroom")
wall = float((pilot / "seconds").read_text())
if wall > 5400:
    raise SystemExit("pilot exceeded 90 minutes; reassess trial time limit")
print(json.dumps(dict(pilot=str(pilot), measured_peak_gib=peak, wall_s=wall, paf_sha256=digest)))
