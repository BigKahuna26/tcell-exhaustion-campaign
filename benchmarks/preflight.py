#!/usr/bin/env python3
"""Hackathon pre-flight check. Run this first on Dec 7.

    python preflight.py            # from the campaign repo or anywhere
    python preflight.py --quick    # skip the scorer round-trip

Verifies, and prints PASS/FAIL per line:
  1. conda environments and the imports each stage needs
  2. staged data files exist and are non-empty
  3. cisTarget databases present and SHA1-correct
  4. the Stage 2 benchmark is still frozen (FROZEN.sha256 matches)
  5. the Stage 3 scorer runs and reproduces the published baseline numbers

Exit status 0 only if every required check passes.
"""
import argparse, hashlib, json, os, subprocess, sys

DATA = os.environ.get("TCELL_DATA", "/Users/trentoncampos/Documents/tcell-exhaustion-data")
# Repo files live in the CHECKOUT, not the data root. They were previously looked up under
# $TCELL_DATA, which only passed on a machine that happened to mirror copies there; a fresh
# clone reported FAIL on a healthy repo.
REPO = os.environ.get("CAMPAIGN_REPO") or os.path.dirname(
    os.path.dirname(os.path.abspath(__file__)))
OK, BAD = [], []


def chk(name, cond, detail="", required=True):
    (OK if cond else BAD if required else OK).append(name)
    flag = "PASS" if cond else ("FAIL" if required else "warn")
    print(f"  [{flag}] {name}" + (f" — {detail}" if detail else ""))
    return cond


def sha1(path, buf=1 << 20):
    h = hashlib.sha1()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(buf), b""):
            h.update(b)
    return h.hexdigest()


def env_import(env, mods):
    """Import modules inside a named conda env; returns dict mod -> version|None."""
    code = ("import json,importlib;out={}\n"
            "import numpy as _n\n"
            "[setattr(_n,k,v) for k,v in (('object',object),('bool',bool),('int',int),"
            "('float',float),('str',str)) if not hasattr(_n,k)]\n"
            f"for m in {mods!r}:\n"
            "    try:\n"
            "        mod=importlib.import_module(m)\n"
            "        out[m]=str(getattr(mod,'__version__','yes'))\n"
            "    except Exception as e:\n"
            "        out[m]=None\n"
            "print(json.dumps(out))")
    exe = os.path.expanduser(f"~/.claude-science/conda/envs/{env}/bin/python")
    if not os.path.exists(exe):
        return None
    try:
        r = subprocess.run([exe, "-c", code], capture_output=True, text=True, timeout=300)
        return json.loads(r.stdout.strip().splitlines()[-1])
    except Exception:
        return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    a = ap.parse_args()

    print("\n== 1. environments ==")
    for env, mods in [("tcell-campaign", ["scanpy", "decoupler", "gseapy", "cnmf", "sklearn"]),
                      ("scenic", ["pyscenic", "ctxcore", "arboreto", "scanpy"])]:
        got = env_import(env, mods)
        if got is None:
            chk(f"env {env}", False, "environment missing or python failed")
            continue
        missing = [m for m, v in got.items() if v is None]
        chk(f"env {env}", not missing,
            "all imports OK" if not missing else f"cannot import {missing}")

    print("\n== 2. staged data ==")
    need = [
        "benchmarks/GSE156728/GSE156728_CD8T_development.h5ad",
        "benchmarks/GSE156728/GSE156728_CD8T_validation.h5ad",
        "benchmarks/eval/cha_mix.h5ad", "benchmarks/eval/zhang_mix.h5ad",
        "benchmarks/eval/zheng_val.h5ad", "benchmarks/eval/januszyk_heldout.h5ad",
        "benchmarks/_sealed/truth_v2.csv.gz",
        "januszyk2026/intermediate/januszyk_human_cd8_intermediate.h5ad",
        "januszyk2026/full/januszyk_human_lymphoid_full.h5ad",
    ]
    for rel in need:
        p = os.path.join(DATA, rel)
        chk(rel, os.path.exists(p) and os.path.getsize(p) > 0,
            f"{os.path.getsize(p)/1e6:.1f} MB" if os.path.exists(p) else "absent")

    # Large reference tables are staged rather than committed (interactions_human.csv is 66 MB),
    # so they are looked for under $TCELL_DATA; the rest ship in the repo.
    for rel in ["reference/interactions_human.csv", "reference/protein_study_bias.csv"]:
        p = os.path.join(DATA, rel)
        chk(rel, os.path.exists(p) and os.path.getsize(p) > 0,
            f"{os.path.getsize(p)/1e6:.1f} MB" if os.path.exists(p) else
            "absent -- card s3-03 needs this and cannot rebuild it offline")

    print("\n== 2b. repo files ==")
    for rel in ["reference/chung_tf_reference.csv", "reference/baxter_epi_reference.csv",
                "benchmarks/score3.py", "benchmarks/score3_januszyk.py",
                "benchmarks/stage3_thresholds.csv"]:
        p = os.path.join(REPO, rel)
        chk(rel, os.path.exists(p) and os.path.getsize(p) > 0,
            f"{os.path.getsize(p)/1e3:.1f} kB" if os.path.exists(p) else "absent (run from the campaign repo)")

    print("\n== 3. cisTarget databases ==")
    cdir = os.path.join(DATA, "cistarget")
    for f in ["hg38_500bp_up_100bp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather",
              "hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather",
              "motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl", "allTFs_hg38.txt"]:
        p = os.path.join(cdir, f)
        if not os.path.exists(p):
            chk(f"cistarget/{f[:44]}", False, "absent")
            continue
        sc = p + ".sha1sum.txt"
        if a.quick or not os.path.exists(sc):
            chk(f"cistarget/{f[:44]}", True, f"{os.path.getsize(p)/1e6:.0f} MB (sha1 not checked)")
        else:
            exp = open(sc).read().split()[0]
            chk(f"cistarget/{f[:44]}", sha1(p) == exp, "sha1 verified")

    print("\n== 4. Stage 2 benchmark frozen ==")
    here = os.path.dirname(os.path.abspath(__file__))
    frozen = None
    for cand in [os.path.join(here, "benchmarks", "FROZEN.sha256"),
                 os.path.join(here, "FROZEN.sha256")]:
        if os.path.exists(cand):
            frozen = cand
            break
    if not frozen:
        chk("FROZEN.sha256", False, "not found (run from the campaign repo)", required=False)
    else:
        # FROZEN.sha256 entries are REPO-ROOT relative ("benchmarks/score.py"), but this script
        # lives in benchmarks/, so resolving against the file's own directory looked for
        # benchmarks/benchmarks/score.py and reported NOT READY on a healthy repo.
        frozen_dir = os.path.dirname(frozen)
        roots = [os.path.dirname(frozen_dir), frozen_dir]
        bad = []
        for line in open(frozen):
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            digest, rel = parts[0], parts[-1].lstrip("*")
            fp = next((os.path.join(r, rel) for r in roots
                       if os.path.exists(os.path.join(r, rel))), None)
            if fp is None:
                bad.append(f"{rel} missing")
            else:
                h = hashlib.sha256(open(fp, "rb").read()).hexdigest()
                if h != digest:
                    bad.append(f"{rel} CHANGED")
        chk("frozen benchmark files", not bad, "; ".join(bad) if bad else "all digests match")

    print("\n== 5. Stage 3 scorer round-trip ==")
    if a.quick:
        print("  [skip] --quick")
    else:
        sub = os.path.join(here, "stage3_baselines", "expression_z")
        ref = os.path.join(REPO, "reference", "chung_tf_reference.csv")
        scorer = os.path.join(REPO, "benchmarks", "score3.py")
        if not (os.path.isdir(sub) and os.path.exists(ref) and os.path.exists(scorer)):
            chk("scorer round-trip", False,
                "need stage3_baselines/expression_z next to this script", required=False)
        else:
            r = subprocess.run([sys.executable, scorer, sub, "--reference", ref],
                               capture_output=True, text=True, timeout=900)
            try:
                res = json.loads(r.stdout)
                c1 = res["criteria"]["C1"]
                cp = c1.get("chung_pairwise", {})
                chk("C1 denominator is 34", c1["n_denominator"] == 34,
                    f'got {c1["n_denominator"]}')
                chk("Chung pairwise reproduces 24/34", cp.get("n_tex_gt_trm") == 24,
                    f'got {cp.get("n_tex_gt_trm")}/{cp.get("n_denominator")}')
                chk("expression_z C2 passes its null", res["criteria"]["C2"]["value"] == 1.0,
                    f'p={res["criteria"]["C2"].get("p_empirical")}')
            except Exception as e:
                chk("scorer round-trip", False, f"{type(e).__name__}: {r.stderr[-200:]}")

    print(f"\n{'='*58}\n{len(OK)} passed, {len(BAD)} failed")
    if BAD:
        print("FAILED: " + "; ".join(BAD))
    print("READY" if not BAD else "NOT READY")
    return 1 if BAD else 0


if __name__ == "__main__":
    sys.exit(main())
