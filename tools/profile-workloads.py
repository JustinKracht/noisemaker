"""From the repository root, run python3 tools/profile-workloads.py OUTPUT_DIR.

Each timed workload runs in a new process. wait4 reports maximum resident
memory in bytes on macOS and KiB on Linux. Profile the same RNG stream in
a second process so profiling cannot inflate reported times or memory.
"""
import csv
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

if sys.platform not in ("darwin", "linux"):
    sys.exit("Peak RSS collection requires macOS or Linux.")
out = Path(sys.argv[1]).resolve()
out.mkdir(parents=True, exist_ok=True)
baseline = "68126c5"
prior = "7b51b93"
cases = [("TKL", 15, 100, "fixed"), ("CB", 15, 25, "fixed"),
         ("WB", 15, 250, "fixed"), ("TKL", 60, 50, "fixed"),
         ("CB", 60, 20, "fixed"), ("WB", 60, 100, "fixed"),
         ("TKL", 15, 15, "refit"), ("CB", 15, 60, "refit"),
         ("WB", 15, 100, "refit"), ("CB", 120, 3, "fixed")]


def run(case, source, version, stage, seed, dest):
    cmd = ["Rscript", "--vanilla", "tools/profile-worker.R", str(source),
           version, stage, str(seed), str(dest), *map(str, case)]
    with subprocess.Popen(cmd) as child:
        _, status, usage = os.wait4(child.pid, 0)
        child.returncode = os.waitstatus_to_exitcode(status)
        if child.returncode:
            raise subprocess.CalledProcessError(child.returncode, cmd)
    return round(usage.ru_maxrss / (2**20 if sys.platform == "darwin" else 1024), 2)


def write(name, rows):
    with (out / name).open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


summary, profile = [], []
with TemporaryDirectory() as tmp:
    sources = {}
    for rev in [baseline, prior]:
        old = Path(tmp) / rev
        old.mkdir()
        files = subprocess.check_output(["git", "ls-tree", "-r", "--name-only",
                                         rev, "R/"], text=True).splitlines()
        for file in files:
            if file.endswith(".R"):
                (old / Path(file).name).write_bytes(
                    subprocess.check_output(["git", "show", f"{rev}:{file}"]))
        sources[rev] = old
    current = Path(tmp) / "current"
    current.mkdir()
    subprocess.check_call(["R", "CMD", "INSTALL", "--preclean", "--clean", "--no-docs",
                           f"--library={current}", "."])
    for index, case in enumerate(cases):
        versions = [(sources[baseline], baseline)] if index < 3 else []
        if case[0] == "CB":
            versions.append((sources[prior], prior))
        versions.append((current, "current"))
        for source, version in versions:
            print(version, case, flush=True)
            for stage in ("measure", "profile"):
                dest = Path(tmp) / f"{stage}.csv"
                rss = run(case, source, version, stage, 9700 + index, dest)
                with dest.open() as f:
                    rows = list(csv.DictReader(f))
                if stage == "measure":
                    summary.append(dict(rows[0], peak_rss_mib=rss))
                else:
                    profile.extend(rows)

write("workloads.csv", summary)
write("profile.csv", profile)
