#!/usr/bin/env python3
"""Run a method command and record its cost for the scorer's compute criterion.

  python benchmarks/run_method.py --out <files_dir>/predictions -- python my_method.py --args ...

Writes <out>/run_record.json: command, wall seconds, peak resident memory of the child process tree
(GB), CPU count, platform. The scorer reads it; a method without a run record scores
'not_assessed' on compute. Stdlib only."""
import json, os, platform, resource, subprocess, sys, time


def main():
    argv = sys.argv[1:]
    if "--" not in argv:
        sys.exit("usage: run_method.py --out DIR -- <command ...>")
    i = argv.index("--"); opts, cmd = argv[:i], argv[i + 1:]
    out = opts[opts.index("--out") + 1] if "--out" in opts else "predictions"
    os.makedirs(out, exist_ok=True)
    t0 = time.time(); rc = subprocess.call(cmd); wall = time.time() - t0
    ru = resource.getrusage(resource.RUSAGE_CHILDREN)
    peak = ru.ru_maxrss / (1024 ** 3 if platform.system() == "Darwin" else 1024 ** 2)  # bytes on macOS, KiB on Linux
    rec = {"command": cmd, "exit_code": rc, "wall_seconds": round(wall, 2), "peak_rss_gb": round(peak, 3),
           "cpu_count": os.cpu_count(), "platform": platform.platform(), "finished_at": time.time()}
    with open(os.path.join(out, "run_record.json"), "w") as fh:
        json.dump(rec, fh, indent=1)
    print(json.dumps(rec)); sys.exit(rc)


if __name__ == "__main__":
    main()
