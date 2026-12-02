#!/usr/bin/env python3
"""Label-free format check of a method's predictions BEFORE submitting (no sealed file is read).

  python benchmarks/check_predictions.py --pred <files_dir>/predictions [--data $TCELL_DATA]

Applies the frozen scorer's own loading rules (benchmarks/score.py: load_pred) to every evaluation set
listed in $TCELL_DATA/benchmarks/eval/eval_manifest.csv, with the cell ids taken from the label-free
evaluation h5ad files, and checks the optional embeddings (C3) and run_record.json (C7).
Predictions are FROZEN the first time the harness scores them: a submission whose predictions then
change is refused. Run this until it prints `ready: true`, then submit once.
"""
import argparse, json, os, sys
import numpy as np, pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from score import load_pred  # noqa: E402  (pure loader; reads no labels)

EMBED_SETS = ("januszyk_heldout", "cha_all")


def cell_ids(h5ad):
    import h5py
    with h5py.File(h5ad, "r") as f:
        g = f["obs"]
        key = g.attrs.get("_index", "_index")
        v = g[key][()]
    return [x.decode() if isinstance(x, bytes) else str(x) for x in v]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pred", required=True)
    ap.add_argument("--data", default=os.environ.get("TCELL_DATA"))
    a = ap.parse_args()
    man = pd.read_csv(os.path.join(a.data, "benchmarks", "eval", "eval_manifest.csv"))
    rep = {"sets": {}, "embeddings": {}, "run_record": None}
    for _, r in man.iterrows():
        ids = cell_ids(os.path.join(a.data, "benchmarks", r["file"]))
        df, err = load_pred(a.pred, r["set_id"], ids)
        cols = [] if df is None else sorted(c for c in df.columns if c == "state" or c == "tex_score" or c.startswith("p_"))
        rep["sets"][r["set_id"]] = {"cells": len(ids), "status": err or "ok", "columns": cols,
                                    "criteria": r["criteria"]}
        if r["set_id"] in EMBED_SETS:
            p = os.path.join(a.pred, r["set_id"] + "_embedding.npy")
            if os.path.exists(p):
                e = np.load(p, mmap_mode="r")
                ok = e.ndim == 2 and e.shape[0] == len(ids) and np.isfinite(np.asarray(e[: min(len(ids), 5000)])).all()
                rep["embeddings"][r["set_id"]] = "ok %s" % (e.shape,) if ok else "bad shape/values %s" % (e.shape,)
            else:
                rep["embeddings"][r["set_id"]] = "absent (C3 not assessed -> no composite)"
    rr = os.path.join(a.pred, "run_record.json")
    if os.path.exists(rr):
        rec = json.load(open(rr))
        rep["run_record"] = "ok (exit %s, %.0f s, %.2f GB)" % (rec.get("exit_code"), rec.get("wall_seconds", 0),
                                                               rec.get("peak_rss_gb", 0))
    else:
        rep["run_record"] = "absent (C7 not assessed -> no composite); write it with benchmarks/run_method.py --out"
    need_cols = all("state" in s["columns"] and "tex_score" in s["columns"] and any(c.startswith("p_") for c in s["columns"])
                    for s in rep["sets"].values() if s["status"] == "ok")
    rep["ready"] = (all(s["status"] == "ok" for s in rep["sets"].values()) and need_cols
                    and all(v.startswith("ok") for v in rep["embeddings"].values())
                    and rep["run_record"].startswith("ok"))
    if not need_cols:
        rep["note"] = "every set needs state, p_<state> columns and tex_score for all seven criteria"
    print(json.dumps(rep, indent=1))
    sys.exit(0 if rep["ready"] else 1)


if __name__ == "__main__":
    main()
