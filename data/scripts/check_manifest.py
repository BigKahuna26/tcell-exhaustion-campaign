#!/usr/bin/env python3
"""Verify a local $TCELL_DATA against data/manifest.csv (and benchmarks/literature manifests if given).
Usage: python data/scripts/check_manifest.py [--data $TCELL_DATA] [--manifest data/manifest.csv] [--fast]
--fast checks presence and size only; default also checks md5. Exit 1 on any mismatch. Stdlib only."""
import argparse, csv, hashlib, os, sys
ap = argparse.ArgumentParser(); ap.add_argument("--data", default=os.environ.get("TCELL_DATA"))
ap.add_argument("--manifest", action="append"); ap.add_argument("--fast", action="store_true"); a = ap.parse_args()
if not a.data:
    sys.exit("set TCELL_DATA (export TCELL_DATA=/abs/path/to/tcell-exhaustion-data) or pass --data")
here = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
mans = a.manifest or [os.path.join(here, "data", "manifest.csv")]
bad = 0
for m in mans:
    for row in csv.DictReader(open(m)):
        p = os.path.join(a.data, row["path"])
        if not os.path.isfile(p):
            print("MISSING ", row["path"]); bad += 1; continue
        if row.get("bytes") and int(float(row["bytes"])) != os.path.getsize(p):
            print("SIZE    ", row["path"]); bad += 1; continue
        if not a.fast and row.get("md5"):
            h = hashlib.md5()
            with open(p, "rb") as fh:
                for b in iter(lambda: fh.read(1 << 24), b""): h.update(b)
            if h.hexdigest() != row["md5"]:
                print("MD5     ", row["path"]); bad += 1; continue
        print("ok      ", row["path"])
print("%d problem(s)" % bad); sys.exit(1 if bad else 0)
