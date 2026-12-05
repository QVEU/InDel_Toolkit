#!/usr/bin/env python
"""Time a command repeatedly without changing it; write JSON measurements.

Example: python benchmark/time_run.py --repeats 3 -- python lib/smelt.py ...
Command stdout is suppressed; generated files are retained. Peak RSS is available
on Unix and is a per-process high-water mark, not summed worker-pool memory.
"""
import argparse
import json
import os
import platform
import statistics
import subprocess
import sys
import tempfile
import time


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("command", nargs=argparse.REMAINDER)
    args = parser.parse_args()
    command = args.command[1:] if args.command[:1] == ["--"] else args.command
    if not command or args.repeats < 1:
        parser.error("provide a command after -- and a positive repeat count")
    runs = []
    for _ in range(args.repeats):
        with tempfile.TemporaryFile(mode="w+") as errors:
            started = time.perf_counter()
            proc = subprocess.Popen(command, stdout=subprocess.DEVNULL, stderr=errors)
            rss = None
            if hasattr(os, "wait4"):
                _, status, usage = os.wait4(proc.pid, 0)
                proc.returncode = os.waitstatus_to_exitcode(status)
                rss = usage.ru_maxrss / (1024 if sys.platform == "darwin" else 1)
            else:
                proc.wait()
            elapsed = time.perf_counter() - started
            if proc.returncode:
                errors.seek(0)
                sys.stderr.write(errors.read())
                raise SystemExit(proc.returncode)
        runs.append({"seconds": elapsed, "max_rss_kib": rss})
    print(json.dumps({"command": command, "platform": platform.platform(), "runs": runs,
                      "median_seconds": statistics.median(r["seconds"] for r in runs)}, indent=2))


if __name__ == "__main__":
    main()
