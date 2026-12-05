"""Launch one rank, with a node-memory watchdog on each local leader."""
import os
import signal
import subprocess
import sys
import time
from pathlib import Path


def available_kib():
    for line in Path("/proc/meminfo").read_text().splitlines():
        if line.startswith("MemAvailable:"):
            return int(line.split()[1])
    raise RuntimeError("missing MemAvailable")


def main():
    if int(os.environ["SLURM_LOCALID"]):
        os.execv(sys.argv[1], sys.argv[1:])
    child = subprocess.Popen(sys.argv[1:])
    while child.poll() is None:
        if available_kib() < 32 * (1 << 20):
            print("stopping rank before node free memory falls below reserve", file=sys.stderr, flush=True)
            child.kill()
            child.wait()
            return 91
        time.sleep(1)
    return child.returncode if child.returncode >= 0 else 128-child.returncode


if __name__ == "__main__":
    sys.exit(main())
