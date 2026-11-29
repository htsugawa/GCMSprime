"""Run fit.R and sample the summed resident memory of its process tree."""

import argparse
import csv
from datetime import datetime, timezone
import os
from pathlib import Path
import subprocess
import sys
import time

import psutil


def measure(cdfs, standard, output):
    output.mkdir(parents=True, exist_ok=True)
    if (output / "analysis").exists():
        raise FileExistsError("Use a fresh output directory.")
    rscript = os.environ.get("RSCRIPT", "Rscript")
    cmd = [
        rscript,
        "--vanilla",
        str(Path(__file__).with_name("fit.R")),
        str(cdfs),
        str(standard),
        str(output),
    ]
    started = datetime.now(timezone.utc)
    clock = time.monotonic()
    peak = 0
    with (output / "run.log").open("w") as log, (output / "memory.csv").open("w", newline="") as f:
        samples = csv.writer(f)
        samples.writerow(["seconds", "processes", "working_set_bytes"])
        with subprocess.Popen(cmd, stdout=log, stderr=subprocess.STDOUT) as job:
            parent = psutil.Process(job.pid)
            while job.poll() is None:
                try:
                    tree = [parent, *parent.children(recursive=True)]
                except psutil.NoSuchProcess:
                    break
                sizes = []
                for process in tree:
                    try:
                        sizes.append(process.memory_info().rss)
                    except (psutil.NoSuchProcess, psutil.AccessDenied):
                        continue
                total = sum(sizes)
                peak = max(peak, total)
                samples.writerow([round(time.monotonic() - clock, 3), len(sizes), total])
                f.flush()
                time.sleep(0.5)
            job.wait()
    with (output / "process.csv").open("w", newline="") as f:
        record = csv.writer(f)
        record.writerow(
            ["exit_code", "wall_seconds", "peak_tree_GiB", "started_utc", "finished_utc"]
        )
        record.writerow(
            [
                job.returncode,
                round(time.monotonic() - clock, 3),
                peak / 2**30,
                started.isoformat(timespec="seconds"),
                datetime.now(timezone.utc).isoformat(timespec="seconds"),
            ]
        )
    return job.returncode


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("cdfs", "standard", "output"):
        parser.add_argument(name, type=Path)
    options = parser.parse_args()
    sys.exit(measure(options.cdfs, options.standard, options.output))
